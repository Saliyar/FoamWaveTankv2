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
  velocity at the surface. A cut face then gets the flux of its wet and its
  dry part without a volume fraction.

  The x nodes are multiples of the spacing in the wave frame, so all
  processors use the same nodes and find the same psi at shared points.
\*---------------------------------------------------------------------------*/

#include "swenseIncident.H"
#include "Grid2Grid.H"
#include "IOdictionary.H"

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

    sfI0_ = label(std::floor(min(xw)/sfDx_)) - 1;
    sfNx_ = max(label(std::floor(max(xw)/sfDx_)) + 3 - sfI0_, label(4));
    sfNzW_ = label(std::ceil((seaLevel_ + sfBand_ - sfZb_)/sfDz_)) + 2;
    sfNzA_ = label(std::ceil((zTop - sfZa_)/sfDz_)) + 2;

    // Water nodes, appended to the points of the wave model
    for (label i = 0; i < sfNx_; ++i)
    {
        const vector c = refPos_ + toMesh(vector((sfI0_ + i)*sfDx_, 0, 0));
        for (label j = 0; j < sfNzW_; ++j) pts.push_back(point(c.x(), c.y(), sfZb_ + j*sfDz_));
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

    Info<< "SWENSE streamFlux: grid spacing " << sfDx_ << " x " << sfDz_ << " m, water nodes "
        << returnReduce(sfNx_*sfNzW_, sumOp<label>()) << ", air nodes " << returnReduce(sfNx_*sfNzA_, sumOp<label>())
        << " (sum over processors)" << endl;
}


void Foam::swenseIncident::streamFlux(surfaceScalarField& phiI) const
{
    const label nx = sfNx_, nw = sfNzW_, na = sfNzA_;

    // Water stream function at the nodes, surface height per column
    scalarList psiW(nx*nw), etaN(nx);
    scalarList u(nw);
    for (label i = 0; i < nx; ++i)
    {
        const label o = offPsi_ + i*nw;
        for (label j = 0; j < nw; ++j) u[j] = toWave(UPt_[o + j]).x();
        etaN[i] = etaPt_[o];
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
    const bool debugStream = mesh_.time().controlDict().lookupOrDefault<bool>("streamFluxDebug", false);
    if (log_ && debugStream)
    {
        const label i = nx/2;
        for (label j = 2; j < na - 1; j += 6)
        {
            const vector v = air_->solver().velocity(xs[i], 0, zs[j]), vw = toWave(UPt_[offPsi_ + i*nw + min(label(std::round((zs[j] + seaLevel_ - sfZb_)/sfDz_)), nw - 1)]);
            Pout<< "SFAIR " << tNow_ << " x " << xs[i] << " z " << zs[j] << " u " << v.x() << " dpsi/dz " << (sfPsiA_[i*na+j+1] - sfPsiA_[i*na+j-1])/(2*sfDz_)
                << " w " << v.z() << " -dpsi/dx " << -(sfPsiA_[(i+1)*na+j] - sfPsiA_[(i-1)*na+j])/(2*sfDx_) << " water u w " << vw.x() << ' ' << vw.z() << nl;
        }
    }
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
        if (log_ && debugStream) Pout<< "SFDBG " << tNow_ << ' ' << xs[i] << ' ' << etaN[i] << ' ' << a << ' ' << b << nl;
        for (label j = 0; j < na; ++j) sfPsiA_[i*na + j] += c;
    }

    // Mesh points: water below the surface, air above it
    const pointField& mp = mesh_.points();
    scalarField psi(mp.size());
    forAll(psi, i)
    {
        const label ix = sfIx_[i];
        const scalar* wx = &sfWx_[4*i];
        scalar eta = 0;
        for (label m = 0; m < 4; ++m) eta += wx[m]*etaN[ix + m];

        const bool wet = mp[i].z() <= eta;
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

// ************************************************************************* //
