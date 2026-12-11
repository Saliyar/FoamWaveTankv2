/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of FoamWaveTank, built on OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

Description
    The isoAdvector of fluxinatorVoF behind waveIsoAdvectorInterface
    (waveIsoAdvector.H). Only the headers of fluxinatorVoF are included here:
    those of geometricVoF have the same names and include guards. Empty
    unless waveIsoFoam is built with fluxinator (FLUXINATOR_GRAVITY).

\*---------------------------------------------------------------------------*/

#ifdef FLUXINATOR_GRAVITY

#include "fvCFD.H"
#include "isoAdvector.H"     // fluxinatorVoF/lnInclude: only fluxinatorVoF has it
// plicRDF.H of fluxinatorVoF: the plain name would find that of geometricVoF first, so it is given relative to the
// include directories (only <fluxinator>/src/*/lnInclude has this sibling)
#include "../../fluxinatorVoF/lnInclude/plicRDF.H"
#include "waveIsoAdvectorInterface.H"

namespace Foam
{

namespace
{

// isoAdvector::skipAdvectReconstruct exists only in a fluxinator that has
// the setter; with another fluxinator the request is an error, and nothing
// changes unless it is asked for
template<class Advector>
auto setSkip(Advector& a, bool skip, int)
 -> decltype(a.skipAdvectReconstruct(skip), void())
{
    a.skipAdvectReconstruct(skip);
}

template<class Advector>
void setSkip(Advector&, bool skip, long)
{
    if (skip)
    {
        FatalErrorInFunction
            << "This fluxinator has no isoAdvector::skipAdvectReconstruct;"
            << " remove swenseSkipAdvectReconstruct or build with a"
            << " fluxinator that has it" << exit(FatalError);
    }
}

// Access to the reconstruction state for saveState() and restoreState(), without changing fluxinator.
// Protected members of reconstructionSchemes: member pointers formed in a derived class (never constructed).
// Private members of plicRDF: the explicit-instantiation idiom ([temp.spec.general]/6).
struct recPeek
:
    public fluxinatorVoF::reconstructionSchemes
{
    typedef fluxinatorVoF::reconstructionSchemes base;
    static boolList base::* cell() { return &recPeek::interfaceCell_; }
    static DynamicField<label> base::* labels() { return &recPeek::interfaceLabels_; }
    static boolList base::* cellOld() { return &recPeek::interfaceCellOld_; }
    static DynamicField<label> base::* labelsOld() { return &recPeek::interfaceLabelsOld_; }
    static Pair<label> base::* timeIter() { return &recPeek::timeIndexAndIter_; }
};

typedef fluxinatorVoF::plicRDF plicRDFType;

struct tagRDF
{
    typedef fluxinatorVoF::reconstructedDistanceFunction plicRDFType::*type;
    friend type get(tagRDF);
};
struct tagNormal
{
    typedef DynamicField<vector> plicRDFType::*type;
    friend type get(tagNormal);
};
template<class Tag, typename Tag::type M>
struct rob
{
    friend typename Tag::type get(Tag)
    {
        return M;
    }
};
template struct rob<tagRDF, &plicRDFType::RDF_>;
template struct rob<tagNormal, &plicRDFType::interfaceNormal_>;

template<class GeoField>
void saveField(const GeoField& f, Field<typename GeoField::value_type>& in, List<Field<typename GeoField::value_type>>& bn)
{
    in = f.primitiveField();
    bn.setSize(f.boundaryField().size());
    forAll(bn, patchi)
    {
        bn[patchi] = f.boundaryField()[patchi];
    }
}
template<class GeoField>
void restoreField
(
    GeoField& f,
    const Field<typename GeoField::value_type>& in,
    const List<Field<typename GeoField::value_type>>& bn
)
{
    f.primitiveFieldRef() = in;
    forAll(bn, patchi)
    {
        f.boundaryFieldRef()[patchi] == bn[patchi];
    }
}

class fluxinatorVoFAdvector
:
    public waveIsoAdvectorInterface
{
    fluxinatorVoF::isoAdvector advector_;

    // Saved reconstruction state (saveState)
    bool saved_ = false;
    // skipAdvectReconstruct as last set, and as saved: part of the state, because the solver sets it after the
    // first advection of a run
    bool skipNow_ = false, sSkip_ = false;
    vectorField sNormal_, sCentre_, sNormalOld_, sCentreOld_;
    List<vectorField> sNormalB_, sCentreB_, sNormalOldB_, sCentreOldB_;
    bool sHasOld_ = false;
    boolList sCell_, sCellOld_;
    DynamicField<label> sLabels_, sLabelsOld_;
    Pair<label> sTimeIter_;
    bool sPlic_ = false;
    scalarField sRDF_;
    List<scalarField> sRDFB_;
    DynamicField<vector> sIfNormal_;

public:

    fluxinatorVoFAdvector
    (
        volScalarField& alpha1,
        const surfaceScalarField& phi,
        const volVectorField& U
    )
    :
        advector_(alpha1, phi, U)
    {}

    void advect() override
    {
        const zeroField Sp;
        const zeroField Su;
        advector_.advect(Sp, Su);
    }

    void advect(const volScalarField& Sp) override
    {
        const zeroField Su;
        advector_.advect(Sp, Su);
    }

    tmp<surfaceScalarField> getRhoPhi
    (
        const dimensionedScalar& rho1,
        const dimensionedScalar& rho2
    ) const override
    {
        return advector_.getRhoPhi(rho1, rho2);
    }

    void reconstruct(bool forceUpdate) override
    {
        advector_.surf().reconstruct(forceUpdate);
    }

    void skipAdvectReconstruct(bool skip) override
    {
        setSkip(advector_, skip, 0);
        skipNow_ = skip;
    }

    void mapAlphaField() override
    {
        advector_.surf().mapAlphaField();
    }

    void saveState() override
    {
        fluxinatorVoF::reconstructionSchemes& r = advector_.surf();

        // The old-time level of the two fields is stored now if it is not yet (as the first reconstruct of the
        // step would), so that both passes of the step see the same old-time values
        volVectorField& n = r.normal();
        volVectorField& c = r.centre();
        sHasOld_ = n.nOldTimes() > 0;
        saveField(n, sNormal_, sNormalB_);
        saveField(c, sCentre_, sCentreB_);
        if (sHasOld_)
        {
            saveField(n.oldTime(), sNormalOld_, sNormalOldB_);
            saveField(c.oldTime(), sCentreOld_, sCentreOldB_);
        }

        sCell_ = r.*recPeek::cell();
        sLabels_ = r.*recPeek::labels();
        sCellOld_ = r.*recPeek::cellOld();
        sLabelsOld_ = r.*recPeek::labelsOld();
        sTimeIter_ = r.*recPeek::timeIter();

        plicRDFType* p = dynamic_cast<plicRDFType*>(&r);
        sPlic_ = bool(p);
        if (p)
        {
            saveField(static_cast<const volScalarField&>(p->*get(tagRDF())), sRDF_, sRDFB_);
            sIfNormal_ = p->*get(tagNormal());
        }
        sSkip_ = skipNow_;
        saved_ = true;
    }

    void restoreState() override
    {
        if (!saved_)
        {
            FatalErrorInFunction << "restoreState() without saveState()" << exit(FatalError);
        }
        fluxinatorVoF::reconstructionSchemes& r = advector_.surf();

        volVectorField& n = r.normal();
        volVectorField& c = r.centre();
        restoreField(n, sNormal_, sNormalB_);
        restoreField(c, sCentre_, sCentreB_);
        if (sHasOld_)
        {
            restoreField(n.oldTime(), sNormalOld_, sNormalOldB_);
            restoreField(c.oldTime(), sCentreOld_, sCentreOldB_);
        }

        r.*recPeek::cell() = sCell_;
        r.*recPeek::labels() = sLabels_;
        r.*recPeek::cellOld() = sCellOld_;
        r.*recPeek::labelsOld() = sLabelsOld_;
        r.*recPeek::timeIter() = sTimeIter_;

        if (skipNow_ != sSkip_)
        {
            setSkip(advector_, sSkip_, 0);
            skipNow_ = sSkip_;
        }

        if (sPlic_)
        {
            plicRDFType& p = dynamic_cast<plicRDFType&>(r);
            restoreField(static_cast<volScalarField&>(p.*get(tagRDF())), sRDF_, sRDFB_);
            p.*get(tagNormal()) = sIfNormal_;
        }
    }

    regIOobject& reconstruction() override
    {
        return advector_.surf();
    }
};

} // End anonymous namespace

} // End namespace Foam


Foam::autoPtr<Foam::waveIsoAdvectorInterface>
Foam::waveIsoAdvectorInterface::NewFluxinatorVoF
(
    volScalarField& alpha1,
    const surfaceScalarField& phi,
    const volVectorField& U
)
{
    return autoPtr<waveIsoAdvectorInterface>
    (
        new fluxinatorVoFAdvector(alpha1, phi, U)
    );
}

#endif
