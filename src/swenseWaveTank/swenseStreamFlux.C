/*---------------------------------------------------------------------------*\
  Incident volume flux from the stream function (waveProperties streamFlux).

  The incident wave is long-crested: in the wave frame u = d(psi)/dz,
  w = -d(psi)/dx. With the vector potential A = (0, -psi, 0) the flux through
  a face is the circulation of A along its edges. An edge is shared by two
  faces of a cell with opposite sign, so the net flux of every cell is zero to
  round-off for any psi and no Poisson equation is needed.

  Water: psi = int_{-h}^{z} u dz of the wave model, 4th order, on a small x-z
  grid; psi = 0 on the bottom, so the bottom flux is zero.
  Air:   psi of the Air2Air modes plus c(x, t), which makes psi continuous at
  z = eta(x, t). c is constant in x when water and air have the same normal
  velocity at the surface.

  VoF has one velocity per face, and the water passing a cut face is this
  velocity times the wet fraction. A cut face must therefore carry the water
  velocity, not the mean of water and air (which often moves the other way).
  All points of a cell with alphaI > 1e-3 take the water value (continued above
  the surface); the mismatch goes to the first faces in the air.

  The x nodes are multiples of the spacing in the wave frame, so all
  processors use the same nodes and find the same psi at shared points.
\*---------------------------------------------------------------------------*/

#include "swenseIncident.H"
#include "Grid2Grid.H"
#include "IOdictionary.H"
#include "syncTools.H"
#include "OSspecific.H"

namespace
{
// First node (relative to i0) and weights of the 4-point Lagrange interpolation at s (in node units), n nodes
inline Foam::label lagrange4(const Foam::scalar s, const Foam::label n, Foam::scalar* w)
{
    Foam::label i = Foam::label(std::floor(s)) - 1;
    i = Foam::max(Foam::label(0), Foam::min(i, n - 4));
    const Foam::scalar x = s - i;
    w[0] = -(x - 1)*(x - 2)*(x - 3)/6;
    w[1] = x*(x - 2)*(x - 3)/2;
    w[2] = -x*(x - 1)*(x - 3)/2;
    w[3] = x*(x - 1)*(x - 2)/6;
    return i;
}
}


void Foam::swenseIncident::buildStreamGrid(std::vector<point>& pts)
{
    const pointField& mp = mesh_.points();
    const label nP = mp.size();

    scalarField xw(nP), yw(nP);
    forAll(mp, i)
    {
        const vector r = toWave(mp[i] - refPos_);
        xw[i] = r.x();
        yw[i] = r.y();
    }

    sfZb_ = gMin(mp.component(vector::Z)());
    const scalar zTop = gMax(mp.component(vector::Z)());
    sfZa_ = seaLevel_ - sfBand_;

    // Moving mesh: the points of a processor may move by streamFluxMargin; the columns stay inside those of the whole tank
    const scalar dX = mesh_.dynamic()
      ? mesh_.thisDb().lookupObject<IOdictionary>("waveProperties").lookupOrDefault<scalar>("streamFluxMargin", 0.6) : 0;
    const scalar x0 = max(min(xw) - dX, gMin(xw)), x1 = min(max(xw) + dX, gMax(xw));
    sfI0_ = label(std::floor(x0/sfDx_)) - 1;
    sfNx_ = max(label(std::floor(x1/sfDx_)) + 3 - sfI0_, label(4));
    sfNzW_ = label(std::ceil((seaLevel_ + sfBand_ - sfZb_)/sfDz_)) + 2;
    sfNzA_ = label(std::ceil((zTop - sfZa_)/sfDz_)) + 2;

    // Water nodes, appended to the points of the wave model
    for (label i = 0; i < sfNx_; ++i)
    {
        const vector c = refPos_ + toMesh(vector((sfI0_ + i)*sfDx_, 0, 0));
        for (label j = 0; j < sfNzW_; ++j) pts.push_back(point(c.x(), c.y(), sfZb_ + j*sfDz_));
    }

    streamPoints();

    Info<< "SWENSE streamFlux: grid spacing " << sfDx_ << " x " << sfDz_ << " m, water nodes "
        << returnReduce(sfNx_*sfNzW_, sumOp<label>()) << ", air nodes " << returnReduce(sfNx_*sfNzA_, sumOp<label>())
        << " (sum over processors)" << endl;
}


// Interpolation of every mesh point on the x-z grid and the edge weights of every face, for the current mesh points
void Foam::swenseIncident::streamPoints()
{
    const pointField& mp = mesh_.points();
    const label nP = mp.size();

    scalarField xw(nP), yw(nP);
    forAll(mp, i)
    {
        const vector r = toWave(mp[i] - refPos_);
        xw[i] = r.x();
        yw[i] = r.y();
    }
    if (nP && (min(xw) < (sfI0_ + 0.5)*sfDx_ || max(xw) > (sfI0_ + sfNx_ - 1.5)*sfDx_))
    {
        FatalErrorInFunction << "Mesh points have left the wave grid of this processor: raise streamFluxMargin" << exit(FatalError);
    }

    sfIx_.setSize(nP); sfIzW_.setSize(nP); sfIzA_.setSize(nP);
    sfWx_.setSize(4*nP); sfWzW_.setSize(4*nP); sfWzA_.setSize(4*nP);
    forAll(mp, i)
    {
        sfIx_[i] = lagrange4(xw[i]/sfDx_ - sfI0_, sfNx_, &sfWx_[4*i]);
        sfIzW_[i] = lagrange4((mp[i].z() - sfZb_)/sfDz_, sfNzW_, &sfWzW_[4*i]);
        sfIzA_[i] = lagrange4((mp[i].z() - sfZa_)/sfDz_, sfNzA_, &sfWzA_[4*i]);
    }

    // flux = sum_edges -(psi1 + psi2)/2 (y2 - y1) = sum_v psi_v [-(y_next - y_prev)/2]
    const faceList& fs = mesh_.faces();
    sfFaceStart_.setSize(fs.size() + 1);
    label n = 0;
    forAll(fs, f) { sfFaceStart_[f] = n; n += fs[f].size(); }
    sfFaceStart_[fs.size()] = n;
    sfFacePt_.setSize(n);
    sfFaceW_.setSize(n);
    forAll(fs, f)
    {
        const face& fc = fs[f];
        forAll(fc, v)
        {
            sfFacePt_[sfFaceStart_[f] + v] = fc[v];
            sfFaceW_[sfFaceStart_[f] + v] = -0.5*(yw[fc[fc.fcIndex(v)]] - yw[fc[fc.rcIndex(v)]]);
        }
    }
}


void Foam::swenseIncident::streamFlux(surfaceScalarField& phiI, const volScalarField& alphaI) const
{
    const label nx = sfNx_, nw = sfNzW_, na = sfNzA_;

    const vectorField& UG = sfFast_ ? sfUG_ : UPt_;
    const scalarField& etaG = sfFast_ ? sfEtaG_ : etaPt_;
    const label offG = sfFast_ ? 0 : offPsi_;

    // Water stream function at the nodes, surface height per column
    scalarList psiW(nx*nw), etaN(nx);
    scalarList u(nw);
    for (label i = 0; i < nx; ++i)
    {
        const label o = offG + i*nw;
        for (label j = 0; j < nw; ++j) u[j] = toWave(UG[o + j]).x();
        etaN[i] = etaG[o];
        scalar* p = &psiW[i*nw];
        p[0] = 0;
        p[1] = sfDz_/24*(9*u[0] + 19*u[1] - 5*u[2] + u[3]);
        for (label j = 2; j < nw - 1; ++j) p[j] = p[j-1] + sfDz_/24*(-u[j-2] + 13*u[j-1] + 13*u[j] - u[j+1]);
        p[nw-1] = p[nw-2] + sfDz_/24*(9*u[nw-1] + 19*u[nw-2] - 5*u[nw-3] + u[nw-4]);
    }

    // Air stream function at the nodes, shifted per column to the water value at the surface
    scalarList xs(nx), zs(na);
    forAll(xs, i) xs[i] = (sfI0_ + i)*sfDx_;
    forAll(zs, j) zs[j] = sfZa_ + j*sfDz_ - seaLevel_;
    air_->solver().streamGrid(xs, zs, sfPsiA_);

    scalar cMin = GREAT, cMax = -GREAT;
    for (label i = 0; i < nx; ++i)
    {
        scalar w[4], a = 0, b = 0;
        if (mag(etaN[i] - seaLevel_) > sfBand_)
        {
            FatalErrorInFunction
                << "Surface height " << etaN[i] << " m is outside the overlap band, seaLevel +- " << sfBand_
                << " m: raise streamFluxBand in constant/waveProperties" << exit(FatalError);
        }
        label k = lagrange4((etaN[i] - sfZb_)/sfDz_, nw, w);
        for (label m = 0; m < 4; ++m) a += w[m]*psiW[i*nw + k + m];
        k = lagrange4((etaN[i] - sfZa_)/sfDz_, na, w);
        for (label m = 0; m < 4; ++m) b += w[m]*sfPsiA_[i*na + k + m];
        const scalar c = a - b;
        cMin = min(cMin, c);
        cMax = max(cMax, c);
        for (label j = 0; j < na; ++j) sfPsiA_[i*na + j] += c;
    }

    // Mesh points: water below the surface, air above it
    const pointField& mp = mesh_.points();
    boolList wetPt(mp.size(), false);
    forAll(alphaI, celli)
    {
        if (alphaI[celli] > 1e-3)
        {
            for (const label p : mesh_.cellPoints()[celli]) wetPt[p] = true;
        }
    }
    syncTools::syncPointList(mesh_, wetPt, orEqOp<bool>(), false);

    scalarField psi(mp.size());
    forAll(psi, i)
    {
        const label ix = sfIx_[i];
        const scalar* wx = &sfWx_[4*i];
        scalar eta = 0;
        for (label m = 0; m < 4; ++m) eta += wx[m]*etaN[ix + m];

        const bool wet = mp[i].z() <= eta || (wetPt[i] && mp[i].z() <= seaLevel_ + sfBand_);
        const label nz = wet ? nw : na, iz = wet ? sfIzW_[i] : sfIzA_[i];
        const scalar* wz = wet ? &sfWzW_[4*i] : &sfWzA_[4*i];
        const scalarList& g = wet ? psiW : sfPsiA_;
        scalar s = 0;
        for (label m = 0; m < 4; ++m)
        {
            const scalar* q = &g[(ix + m)*nz + iz];
            s += wx[m]*(wz[0]*q[0] + wz[1]*q[1] + wz[2]*q[2] + wz[3]*q[3]);
        }
        psi[i] = s;
    }

    auto flux = [&](const label f) -> scalar
    {
        scalar s = 0;
        for (label k = sfFaceStart_[f]; k < sfFaceStart_[f + 1]; ++k) s += sfFaceW_[k]*psi[sfFacePt_[k]];
        return s;
    };

    scalarField& pf = phiI.primitiveFieldRef();
    forAll(pf, f) pf[f] = flux(f);
    forAll(phiI.boundaryField(), patchi)
    {
        fvsPatchScalarField& pb = phiI.boundaryFieldRef()[patchi];
        const label s = pb.patch().start();
        forAll(pb, f) pb[f] = flux(s + f);
    }

    if (log_)
    {
        // c varies in x only by the mismatch of the normal velocities of water and air at the surface
        Info<< "SWENSE streamFlux: spread of the surface offset c(x) " << returnReduce(cMax, maxOp<scalar>()) - returnReduce(cMin, minOp<scalar>())
            << " m2/s, max|psi| " << gMax(mag(psi)()) << " m2/s" << endl;
    }
}


void Foam::swenseIncident::setupFast()
{
    g2g_->setupPoints(sfPts_);
    sfEtaG_.setSize(sfPts_.size(), 0.0);
    sfPExG_.setSize(sfPts_.size(), 0.0);
    sfUG_.setSize(sfPts_.size(), vector::zero);

    // Air2Air rows of the air nodes
    const label na = sfNx_*sfNzA_;
    scalarList xs(na), ys(na, 0.0), zs(na);
    for (label i = 0; i < sfNx_; ++i)
    {
        for (label j = 0; j < sfNzA_; ++j)
        {
            xs[i*sfNzA_ + j] = (sfI0_ + i)*sfDx_;
            zs[i*sfNzA_ + j] = sfZa_ + j*sfDz_ - seaLevel_;
        }
    }
    air_->solver().buildTables(xs, ys, zs, sfAirIx_, sfAirIy_, sfAirIz_);

    const label n = pts_.size();
    streamCentres();

    etaPt_.setSize(n, 0.0);
    pExPt_.setSize(n, 0.0);
    UPt_.setSize(n, vector::zero);
    pExSPt_.setSize(n, 0.0);
    pAPt_.setSize(n, 0.0);
    UAPt_.setSize(n, vector::zero);
    sfHaveW_.setSize(n, false);
    sfHaveA_.setSize(n, false);
}


// Interpolation in x of the cell and boundary face centres
void Foam::swenseIncident::streamCentres()
{
    const label n = pts_.size();
    sfPIx_.setSize(n);
    sfPWx_.setSize(4*n);
    forAll(pts_, ip)
    {
        sfPIx_[ip] = lagrange4(toWave(pts_[ip] - refPos_).x()/sfDx_ - sfI0_, sfNx_, &sfPWx_[4*ip]);
    }
}


void Foam::swenseIncident::evaluateFast(const scalar t)
{
    const label nx = sfNx_, nw = sfNzW_, na = sfNzA_;

    if (sfTable_)
    {
        scalar w[6];
        const label i0 = Air2AirEnhanced::recordWeights(t + refTime_, tabDt_, air_->solver().nRecords(), w);
        if (i0 + 5 >= tabN_)
        {
            FatalErrorInFunction
                << "time " << t << " s is beyond the wave table (" << tabN_ << " records); remove waveTable and restart"
                << exit(FatalError);
        }
        const label n = sfEtaG_.size();
        scalarField ux(n, 0.0), uz(n, 0.0);
        sfEtaG_ = 0;
        sfPExG_ = 0;
        for (label m = 0; m < 6; ++m)
        {
            const scalarList& v = tableRecord(i0 + m);
            for (label k = 0; k < n; ++k)
            {
                sfEtaG_[k] += w[m]*v[4*k];
                ux[k] += w[m]*v[4*k + 1];
                uz[k] += w[m]*v[4*k + 2];
                sfPExG_[k] += w[m]*v[4*k + 3];
            }
        }
        for (label k = 0; k < n; ++k) sfUG_[k] = toMesh(vector(ux[k], 0, uz[k]));
    }
    else
    {
        g2g_->evaluatePoints(t, sfEtaG_, sfUG_, sfPExG_);
    }

    sfUA_.resize_nocopy(nx*na);
    sfPA_.resize_nocopy(nx*na);
    forAll(sfUA_, k) air_->solver().flowTables(sfAirIx_[k], sfAirIy_[k], sfAirIz_[k], sfUA_[k], sfPA_[k]);

    // Excess pressure on the surface, per column
    scalarList pS(nx);
    for (label i = 0; i < nx; ++i)
    {
        scalar w[4];
        const label k = lagrange4((sfEtaG_[i*nw] - sfZb_)/sfDz_, nw, w);
        pS[i] = 0;
        for (label m = 0; m < 4; ++m) pS[i] += w[m]*sfPExG_[i*nw + k + m];
    }

    // Points: surface height and pressure now; the water and air values at the first use (pointWater, pointAir), since
    // most points need only one of them
    forAll(pts_, ip)
    {
        const scalar* wx = &sfPWx_[4*ip];
        const label ix = sfPIx_[ip];
        scalar eta = 0, ps = 0;
        for (label m = 0; m < 4; ++m)
        {
            eta += wx[m]*sfEtaG_[(ix + m)*nw];
            ps += wx[m]*pS[ix + m];
        }
        etaPt_[ip] = eta;
        pExSPt_[ip] = ps;
    }
    sfHaveW_ = false;
    sfHaveA_ = false;
}


// Water values at point ip: up to the band above the sea level; a point further up takes the value at the edge of the band
// (the blend uses water only where alphaI > 0)
void Foam::swenseIncident::pointWater(const label ip) const
{
    sfHaveW_[ip] = true;
    const scalar* wx = &sfPWx_[4*ip];
    const label ix = sfPIx_[ip], nw = sfNzW_;
    scalar wz[4];
    const label k = lagrange4((min(pts_[ip].z(), seaLevel_ + sfBand_) - sfZb_)/sfDz_, nw, wz);
    vector u(Zero);
    scalar p = 0;
    for (label m = 0; m < 4; ++m)
    {
        for (label l = 0; l < 4; ++l)
        {
            const scalar w = wx[m]*wz[l];
            const label q = (ix + m)*nw + k + l;
            u += w*sfUG_[q];
            p += w*sfPExG_[q];
        }
    }
    UPt_[ip] = u;
    pExPt_[ip] = p;
}


// Air values at point ip, down to the band below the sea level
void Foam::swenseIncident::pointAir(const label ip) const
{
    sfHaveA_[ip] = true;
    const scalar z = pts_[ip].z();
    if (z < seaLevel_ - sfBand_) return;
    const scalar* wx = &sfPWx_[4*ip];
    const label ix = sfPIx_[ip], na = sfNzA_;
    scalar wz[4];
    const label k = lagrange4((z - sfZa_)/sfDz_, na, wz);
    vector u(Zero);
    scalar p = 0;
    for (label m = 0; m < 4; ++m)
    {
        for (label l = 0; l < 4; ++l)
        {
            const scalar w = wx[m]*wz[l];
            const label q = (ix + m)*na + k + l;
            u += w*sfUA_[q];
            p += w*sfPA_[q];
        }
    }
    UAPt_[ip] = u;
    pAPt_[ip] = p;
}


Foam::scalar Foam::swenseIncident::etaGrid(const point& p) const
{
    scalar w[4], eta = 0;
    const label ix = lagrange4(toWave(p - refPos_).x()/sfDx_ - sfI0_, sfNx_, w);
    for (label m = 0; m < 4; ++m) eta += w[m]*sfEtaG_[(ix + m)*sfNzW_];
    return eta;
}


void Foam::swenseIncident::buildTable()
{
    Time& rt = const_cast<Time&>(mesh_.time());
    tabDt_ = air_->solver().getDt();
    tabI0_ = returnReduce(sfI0_, minOp<label>());
    tabNx_ = returnReduce(sfI0_ + sfNx_, maxOp<label>()) - tabI0_;
    tabN_ = min
    (
        label(std::ceil((rt.endTime().value() + refTime_)/tabDt_)) + 4,
        label(air_->solver().nRecords())
    );
    tabPer_ = (tabN_ + Pstream::nProcs() - 1)/Pstream::nProcs();
    tabIdx_.setSize(6, -1);
    tabVal_.setSize(6);

    const fileName dir(rt.globalPath()/"waveTable");
    OStringStream key;
    key.precision(12);
    key << "x0 " << tabI0_ << " nx " << tabNx_ << " nz " << sfNzW_ << " dx " << sfDx_ << " dz " << sfDz_ << " zb " << sfZb_
        << " ref " << refPos_ << ' ' << theta_ << ' ' << refTime_ << " dt " << tabDt_ << " per " << tabPer_
        << " modes " << fileSize(rt.globalPath()/"constant"/"modes_HOS_SWENSE.dat");
    label have = 0, have0Per = 0;
    if (Pstream::master())
    {
        std::ifstream is(dir/"header");
        std::string l;
        // the records per part (per) are taken from the header: a table serves any number of processors
        auto bare = [](std::string s)
        {
            const auto i = s.find(" per ");
            if (i == std::string::npos) return s;
            const auto j = s.find(' ', i + 5);
            return s.substr(0, i) + (j == std::string::npos ? std::string() : s.substr(j));
        };
        if (is.good() && std::getline(is, l) && bare(l) == bare(key.str()))
        {
            is >> have;
            have0Per = std::stol(l.substr(l.find(" per ") + 5));
        }
        mkDir(dir);
    }
    Pstream::broadcast(have);
    Pstream::broadcast(have0Per);
    if (have >= tabN_)
    {
        tabPer_ = have0Per;
        Info<< "SWENSE streamFluxTable: using " << dir << ", " << have << " records" << endl;
        return;
    }

    // Grid2Grid reads its time from the database: step through the records of this processor, then restore the time
    const scalar t0 = rt.value();
    const label i0 = rt.timeIndex();
    const int lev = infoDetailLevel;
    clockValue start(clockValue::now());
    const label r0 = min(Pstream::myProcNo()*tabPer_, tabN_), r1 = min(r0 + tabPer_, tabN_);

    pointField nodes(tabNx_*sfNzW_);
    for (label i = 0; i < tabNx_; ++i)
    {
        const vector c = refPos_ + toMesh(vector((tabI0_ + i)*sfDx_, 0, 0));
        for (label j = 0; j < sfNzW_; ++j) nodes[i*sfNzW_ + j] = point(c.x(), c.y(), sfZb_ + j*sfDz_);
    }
    g2g_->setupPoints(nodes);
    scalarField eta(nodes.size()), p(nodes.size());
    vectorField u(nodes.size());
    std::vector<double> buf(4*nodes.size());

    std::ofstream os(dir/("part_" + Foam::name(Pstream::myProcNo())), std::ios::binary);
    infoDetailLevel = 0;
    for (label r = r0; r < r1; ++r)
    {
        const scalar t = r*tabDt_ - refTime_;
        rt.setTime(t, i0);
        const_cast<waveTheories::externalWaveForcing&>(ext_).step();
        g2g_->evaluatePoints(t, eta, u, p);
        forAll(eta, k)
        {
            const vector uw = toWave(u[k]);
            buf[4*k] = eta[k]; buf[4*k + 1] = uw.x(); buf[4*k + 2] = uw.z(); buf[4*k + 3] = p[k];
        }
        os.write(reinterpret_cast<const char*>(buf.data()), buf.size()*sizeof(double));
    }
    os.close();
    infoDetailLevel = lev;
    rt.setTime(t0, i0);
    if (!os.good()) FatalErrorInFunction << "Could not write " << dir << exit(FatalError);

    label done = returnReduce(r1 - r0, sumOp<label>());
    if (Pstream::master())
    {
        std::ofstream h(dir/"header");
        h << key.str() << '\n' << done << '\n';
    }
    Info<< "SWENSE streamFluxTable: " << done << " records of " << nodes.size() << " nodes written in "
        << double(clockValue::now() - start) << " s" << endl;
}


const Foam::scalarList& Foam::swenseIncident::tableRecord(const label r)
{
    const label slot = r % 6;
    if (tabIdx_[slot] != r)
    {
        const label part = r/tabPer_;
        if (part != tabPart_)
        {
            tabIn_.reset(new std::ifstream(mesh_.time().globalPath()/"waveTable"/("part_" + Foam::name(part)), std::ios::binary));
            tabPart_ = part;
        }
        const label n = 4*sfNx_*sfNzW_;
        tabVal_[slot].setSize(n);
        const std::streamoff pos = std::streamoff(r - part*tabPer_)*4*tabNx_*sfNzW_ + 4*(sfI0_ - tabI0_)*sfNzW_;
        tabIn_->seekg(pos*std::streamoff(sizeof(double)));
        tabIn_->read(reinterpret_cast<char*>(tabVal_[slot].data()), n*sizeof(double));
        if (!tabIn_->good()) FatalErrorInFunction << "Could not read record " << r << " of waveTable" << exit(FatalError);
        tabIdx_[slot] = r;
    }
    return tabVal_[slot];
}

// ************************************************************************* //
