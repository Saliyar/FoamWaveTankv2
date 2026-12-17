#include "Grid2GridTable.H"
#include "addToRunTimeSelectionTable.H"
#include "OSspecific.H"
#include "PstreamReduceOps.H"
#include "clockValue.H"

namespace
{
using Foam::scalar;

// Cubic B-spline basis B_j(x), j = 0..5, and derivatives, on a knot vector
// of 10 knots (order 4); x in [kv[0], kv[9]]
void bsplBasis(const scalar* kv, const scalar x, scalar* B, scalar* dB)
{
    const int nK = 10;
    scalar N[10][4];
    for (int i = 0; i < nK; ++i)
        for (int p = 0; p < 4; ++p) N[i][p] = 0;

    for (int i = 0; i < nK - 1; ++i)
    {
        if (kv[i] < kv[i+1])
        {
            if ((x >= kv[i] && x < kv[i+1]) || (x == kv[nK-1] && kv[i+1] == kv[nK-1]))
            {
                N[i][0] = 1;
            }
        }
    }

    for (int p = 1; p <= 3; ++p)
    {
        for (int i = 0; i < nK - 1 - p; ++i)
        {
            scalar a = 0, b = 0;
            const scalar d1 = kv[i+p] - kv[i];
            const scalar d2 = kv[i+p+1] - kv[i+1];
            if (d1 > 0) a = (x - kv[i])/d1*N[i][p-1];
            if (d2 > 0) b = (kv[i+p+1] - x)/d2*N[i+1][p-1];
            N[i][p] = a + b;
        }
    }

    for (int j = 0; j < 6; ++j)
    {
        B[j] = N[j][3];
        scalar d = 0;
        const scalar d1 = kv[j+3] - kv[j];
        const scalar d2 = kv[j+4] - kv[j+1];
        if (d1 > 0) d += N[j][2]/d1;
        if (d2 > 0) d -= N[j+1][2]/d2;
        dB[j] = 3*d;
    }
}

// Inverse of a 6x6 matrix by Gauss-Jordan elimination with partial pivoting
void invert6(scalar M[6][6], scalar Minv[6][6])
{
    scalar a[6][12];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 12; ++j)
            a[i][j] = (j < 6) ? M[i][j] : ((j - 6) == i ? 1.0 : 0.0);

    for (int c = 0; c < 6; ++c)
    {
        int piv = c;
        for (int r = c + 1; r < 6; ++r)
            if (std::fabs(a[r][c]) > std::fabs(a[piv][c])) piv = r;
        for (int j = 0; j < 12; ++j) std::swap(a[c][j], a[piv][j]);
        const scalar d = a[c][c];
        for (int j = 0; j < 12; ++j) a[c][j] /= d;
        for (int r = 0; r < 6; ++r)
        {
            if (r == c) continue;
            const scalar f = a[r][c];
            for (int j = 0; j < 12; ++j) a[r][j] -= f*a[c][j];
        }
    }

    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            Minv[i][j] = a[i][j+6];
}


// First record and weights of the six records of Grid2Grid at time t
int recordWeights(scalar t, scalar dt, int nRec, scalar* w)
{
    int i0 = int(std::ceil(std::max(t, scalar(0))/dt)) - 3;
    i0 = std::min(std::max(i0, 0), nRec - 6);

    scalar tau[6];
    for (int j = 0; j < 6; ++j) tau[j] = (i0 + j)*dt;
    const scalar kv[10] = {tau[0], tau[0], tau[0], tau[0], tau[2], tau[3], tau[5], tau[5], tau[5], tau[5]};

    scalar M[6][6], Minv[6][6], dB[6], Bt[6];
    for (int i = 0; i < 6; ++i)
    {
        scalar B[6];
        bsplBasis(kv, tau[i], B, dB);
        for (int j = 0; j < 6; ++j) M[i][j] = B[j];
    }
    invert6(M, Minv);
    bsplBasis(kv, t, Bt, dB);
    for (int i = 0; i < 6; ++i)
    {
        w[i] = 0;
        for (int j = 0; j < 6; ++j) w[i] += Minv[j][i]*Bt[j];
    }
    return i0;
}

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

namespace Foam
{
namespace waveTheories
{
defineTypeNameAndDebug(Grid2GridTable, 0);
addToRunTimeSelectionTable(externalWaveForcing, Grid2GridTable, externalWaveForcing);


Grid2GridTable::Grid2GridTable(IOobject io, Time& rT, const fvMesh& mesh)
:
    Grid2Grid(io, rT, mesh),
    dx_(coeffDict_.lookupOrDefault<scalar>("tableDx", 0.05)),
    dz_(coeffDict_.lookupOrDefault<scalar>("tableDz", 0.05)),
    band_(coeffDict_.lookupOrDefault<scalar>("tableBand", 0.5)),
    tNow_(-GREAT),
    idx_(6, -1),
    val_(6),
    part_(-1)
{
    if (Tsoft_ > 0) FatalErrorInFunction << "Grid2GridTable needs Tsoft 0" << exit(FatalError);
    readHeader();

    const pointField& mp = mesh.points();
    scalar x0 = GREAT, x1 = -GREAT;
    forAll(mp, i)
    {
        double X, Y, Z;
        getGrid2GridPosition(mp[i], X, Y, Z);
        x0 = min(x0, scalar(X));
        x1 = max(x1, scalar(X));
    }
    zb_ = gMin(mp.component(vector::Z)()) - seaLevel_;
    i0_ = label(std::floor(x0/dx_)) - 1;
    nx_ = max(label(std::floor(x1/dx_)) + 3 - i0_, label(4));
    nz_ = label(std::ceil((band_ - zb_)/dz_)) + 2;
    build();

    const label n = nx_*nz_;
    eta_.setSize(nx_); ux_.setSize(n); uz_.setSize(n); p_.setSize(n);
}


void Grid2GridTable::readHeader()
{
    // HOS-NWT modes file: 18 characters per number; n1, n3_add, n2, dt*, T_stop*, xlen*, ylen*, h
    const fileName f(mesh_.time().globalPath()/"constant"/"modes_HOS_SWENSE.dat");
    std::ifstream is(f, std::ios::binary);
    std::string b(18*8, ' ');
    is.read(&b[0], 18*8);
    if (!is.good()) FatalErrorInFunction << "Cannot read " << f << exit(FatalError);
    scalar hd[8];
    for (int i = 0; i < 8; ++i)
    {
        std::string s = b.substr(18*i, 18);
        for (char& c : s) if (c == 'D' || c == 'd') c = 'E';
        hd[i] = std::strtod(s.c_str(), nullptr);
    }
    const double n1 = std::floor(hd[0] + 0.5), n2 = std::floor(hd[2] + 0.5);
    dt_ = hd[3]*std::sqrt(hd[7]/mag(g_));
    nRec_ = label(double(fileSize(f))/(18.0*n1*8*n2)) - 1;
}


void Grid2GridTable::build()
{
    Time& rt = rT_;
    tabI0_ = returnReduce(i0_, minOp<label>());
    tabNx_ = returnReduce(i0_ + nx_, maxOp<label>()) - tabI0_;
    tabN_ = min(label(std::ceil((rt.endTime().value() + referenceTime_)/dt_)) + 4, nRec_);
    per_ = (tabN_ + Pstream::nProcs() - 1)/Pstream::nProcs();

    const fileName dir(rt.globalPath()/"waveTable");
    OStringStream key;
    key.precision(12);
    key << "conventional x0 " << tabI0_ << " nx " << tabNx_ << " nz " << nz_ << " dx " << dx_ << " dz " << dz_ << " zb " << zb_
        << " ref " << referencePosition_ << ' ' << referenceThetaRad_ << ' ' << referenceTime_ << " dt " << dt_ << " per " << per_;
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
        per_ = have0Per;
        Info<< "Grid2GridTable: using " << dir << ", " << have << " records" << endl;
        return;
    }

    const scalar t0 = rt.value();
    const label ti = rt.timeIndex();
    const int lev = infoDetailLevel;
    clockValue start(clockValue::now());
    const label r0 = min(Pstream::myProcNo()*per_, tabN_), r1 = min(r0 + per_, tabN_);

    pointField nodes(tabNx_*nz_);
    for (label i = 0; i < tabNx_; ++i)
    {
        for (label j = 0; j < nz_; ++j)
        {
            nodes[i*nz_ + j] = referencePosition_ + (transMatrixToOF_ & vector((tabI0_ + i)*dx_, 0, zb_ + j*dz_ + seaLevel_));
        }
    }
    setupPoints(nodes);
    scalarField e(nodes.size()), p(nodes.size());
    vectorField u(nodes.size());
    std::vector<double> buf(4*nodes.size());
    std::ofstream os(dir/("part_" + Foam::name(Pstream::myProcNo())), std::ios::binary);
    infoDetailLevel = 0;
    for (label r = r0; r < r1; ++r)
    {
        const scalar t = r*dt_ - referenceTime_;
        rt.setTime(t, ti);
        Grid2Grid::step();
        evaluatePoints(t, e, u, p);
        forAll(e, k)
        {
            const vector uw = transMatrixFromOF_ & u[k];
            buf[4*k] = e[k]; buf[4*k + 1] = uw.x(); buf[4*k + 2] = uw.z(); buf[4*k + 3] = p[k];
        }
        os.write(reinterpret_cast<const char*>(buf.data()), buf.size()*sizeof(double));
    }
    os.close();
    infoDetailLevel = lev;
    rt.setTime(t0, ti);
    if (!os.good()) FatalErrorInFunction << "Could not write " << dir << exit(FatalError);
    const label done = returnReduce(r1 - r0, sumOp<label>());
    if (Pstream::master())
    {
        std::ofstream h(dir/"header");
        h << key.str() << '\n' << done << '\n';
    }
    Info<< "Grid2GridTable: " << done << " records of " << nodes.size() << " nodes written in "
        << double(clockValue::now() - start) << " s" << endl;
}


const scalarList& Grid2GridTable::record(const label r) const
{
    const label slot = r % 6;
    if (idx_[slot] != r)
    {
        const label part = r/per_;
        if (part != part_)
        {
            in_.reset(new std::ifstream(mesh_.time().globalPath()/"waveTable"/("part_" + Foam::name(part)), std::ios::binary));
            part_ = part;
        }
        const label n = 4*nx_*nz_;
        val_[slot].setSize(n);
        const std::streamoff pos = std::streamoff(r - part*per_)*4*tabNx_*nz_ + 4*(i0_ - tabI0_)*nz_;
        in_->seekg(pos*std::streamoff(sizeof(double)));
        in_->read(reinterpret_cast<char*>(val_[slot].data()), n*sizeof(double));
        if (!in_->good()) FatalErrorInFunction << "Could not read record " << r << " of waveTable" << exit(FatalError);
        idx_[slot] = r;
    }
    return val_[slot];
}


void Grid2GridTable::update(const scalar t) const
{
    if (t == tNow_) return;
    tNow_ = t;
    scalar w[6];
    const label r0 = recordWeights(t + referenceTime_, dt_, nRec_, w);
    if (r0 + 5 >= tabN_) FatalErrorInFunction << "time " << t << " s is beyond the wave table (" << tabN_ << " records)" << exit(FatalError);
    eta_ = 0; ux_ = 0; uz_ = 0; p_ = 0;
    for (label m = 0; m < 6; ++m)
    {
        const scalarList& v = record(r0 + m);
        for (label i = 0; i < nx_; ++i) eta_[i] += w[m]*v[4*i*nz_];
        forAll(ux_, k) { ux_[k] += w[m]*v[4*k + 1]; uz_[k] += w[m]*v[4*k + 2]; p_[k] += w[m]*v[4*k + 3]; }
    }
}


void Grid2GridTable::weights(const point& x, label& ix, label& iz, scalar* wx, scalar* wz) const
{
    double X, Y, Z;
    getGrid2GridPosition(x, X, Y, Z);
    const scalar s = X/dx_ - i0_;
    if (s < 0 || s > nx_ - 1) FatalErrorInFunction << "point " << x << " is outside the wave table" << exit(FatalError);
    ix = lagrange4(s, nx_, wx);
    iz = lagrange4((min(scalar(Z), band_) - zb_)/dz_, nz_, wz);
}


scalar Grid2GridTable::eta(const point& x, const scalar& t) const
{
    update(t);
    label ix, iz;
    scalar wx[4], wz[4], s = 0;
    weights(x, ix, iz, wx, wz);
    for (label m = 0; m < 4; ++m) s += wx[m]*eta_[ix + m];
    return s;
}


scalar Grid2GridTable::pExcess(const point& x, const scalar& t) const
{
    update(t);
    label ix, iz;
    scalar wx[4], wz[4], s = 0;
    weights(x, ix, iz, wx, wz);
    for (label m = 0; m < 4; ++m) for (label l = 0; l < 4; ++l) s += wx[m]*wz[l]*p_[(ix + m)*nz_ + iz + l];
    return s;
}


vector Grid2GridTable::U(const point& x, const scalar& t) const
{
    update(t);
    label ix, iz;
    scalar wx[4], wz[4], a = 0, b = 0;
    weights(x, ix, iz, wx, wz);
    for (label m = 0; m < 4; ++m) for (label l = 0; l < 4; ++l)
    {
        const label k = (ix + m)*nz_ + iz + l;
        a += wx[m]*wz[l]*ux_[k];
        b += wx[m]*wz[l]*uz_[k];
    }
    return transMatrixToOF_ & vector(a, 0, b);
}

}
}
