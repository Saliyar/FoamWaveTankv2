/*---------------------------------------------------------------------------*\
    floatStepperSWENSE: access to the private member RDF_ of
    Foam::reconstruction::plicRDF (OpenFOAM v2506, plicRDF.H:118).

    Why: reconstructedDistanceFunction::constructRDF leaves a cell next to the
    interface unchanged when no stencil neighbour has an interface normal
    (reconstructedDistanceFunction.C:323-326), so the RDF field carries state
    from one reconstruction to the next. Both advectors register their RDF
    under the same name "RDF", so the registry holds only one of them; the
    reset needs both (Pass 1b).

    The standard explicit-instantiation idiom: an explicit template
    instantiation may name a private member ([temp.spec.general]/6), and the
    friend function gives the member pointer back. No OpenFOAM file changes.
\*---------------------------------------------------------------------------*/

#ifndef fsPlicRDFAccess_H
#define fsPlicRDFAccess_H

#include "plicRDF.H"

namespace Foam
{
namespace fsAccess
{

struct plicRDF_RDF
{
    typedef reconstructedDistanceFunction reconstruction::plicRDF::*type;
    friend type get(plicRDF_RDF);
};

template<class Tag, typename Tag::type M>
struct rob
{
    friend typename Tag::type get(Tag)
    {
        return M;
    }
};

template struct rob<plicRDF_RDF, &reconstruction::plicRDF::RDF_>;

//- The RDF field of a plicRDF reconstruction, or nullptr for another scheme
inline volScalarField* rdfOf(reconstructionSchemes& surf)
{
    reconstruction::plicRDF* p = dynamic_cast<reconstruction::plicRDF*>(&surf);
    if (!p)
    {
        return nullptr;
    }
    return &(p->*get(plicRDF_RDF()));
}

} // End namespace fsAccess
} // End namespace Foam

#endif
