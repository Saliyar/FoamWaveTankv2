/*---------------------------------------------------------------------------*\
    floatStepperSWENSE: snapshot of one field (current values and, when the
    field keeps one, its old-time level), restore, bitwise compare, and the
    restart copy of the current values.

    Used for the reset after the zero-acceleration fluid pass (spec item 2)
    and for an exact restart (Pass 1c). Only values are copied; no new field
    is registered.
\*---------------------------------------------------------------------------*/

#ifndef fsSnapshot_H
#define fsSnapshot_H

#include "GeometricField.H"
#include "calculatedFvPatchFields.H"
#include "calculatedFvsPatchFields.H"
#include "mixedFvPatchField.H"
#include "directionMixedFvPatchField.H"
#include "fixedGradientFvPatchField.H"
#include <cstring>
#include <type_traits>

namespace Foam
{

template<class Type, template<class> class PatchField, class GeoMesh>
class fsFieldSnap
{
public:

    typedef GeometricField<Type, PatchField, GeoMesh> FieldType;

private:

    FieldType& f_;
    const word tag_;
    const bool withOld_;
    bool hasOld_;
    Field<Type> cur_;
    List<Field<Type>> curB_;
    Field<Type> old_;
    List<Field<Type>> oldB_;

    // Patch members that are not patch values (vol fields only). They enter
    // the result before the next updateCoeffs, e.g. the assignment operator
    // of inletOutlet uses valueFraction and refValue
    // (inletOutletFvPatchField.C:143-153): Pass 1 attempt 3 found
    // alphaI = alphaI.oldTime() differing between the passes there.
    List<Field<Type>> mixRefV_, mixRefG_;
    List<scalarField> mixVF_;
    List<Field<Type>> dirRefV_, dirRefG_;
    List<symmTensorField> dirVF_;
    List<Field<Type>> fixGrad_;

    static constexpr bool isVol =
        std::is_same<PatchField<Type>, fvPatchField<Type>>::value;

    void getPatchMembers()
    {
        if constexpr (isVol)
        {
            const auto& bf = f_.boundaryField();
            const label n = bf.size();
            mixRefV_.setSize(n); mixRefG_.setSize(n); mixVF_.setSize(n);
            dirRefV_.setSize(n); dirRefG_.setSize(n); dirVF_.setSize(n);
            fixGrad_.setSize(n);
            forAll(bf, patchi)
            {
                const auto* mp =
                    dynamic_cast<const mixedFvPatchField<Type>*>(&bf[patchi]);
                if (mp)
                {
                    mixRefV_[patchi] = mp->refValue();
                    mixRefG_[patchi] = mp->refGrad();
                    mixVF_[patchi] = mp->valueFraction();
                }
                const auto* dp =
                    dynamic_cast<const directionMixedFvPatchField<Type>*>
                    (&bf[patchi]);
                if (dp)
                {
                    dirRefV_[patchi] = dp->refValue();
                    dirRefG_[patchi] = dp->refGrad();
                    dirVF_[patchi] = dp->valueFraction();
                }
                const auto* gp =
                    dynamic_cast<const fixedGradientFvPatchField<Type>*>
                    (&bf[patchi]);
                if (gp)
                {
                    fixGrad_[patchi] = gp->gradient();
                }
            }
        }
    }

    void putPatchMembers()
    {
        if constexpr (isVol)
        {
            auto& bf = f_.boundaryFieldRef();
            forAll(bf, patchi)
            {
                auto* mp = dynamic_cast<mixedFvPatchField<Type>*>(&bf[patchi]);
                if (mp)
                {
                    mp->refValue() = mixRefV_[patchi];
                    mp->refGrad() = mixRefG_[patchi];
                    mp->valueFraction() = mixVF_[patchi];
                }
                auto* dp =
                    dynamic_cast<directionMixedFvPatchField<Type>*>
                    (&bf[patchi]);
                if (dp)
                {
                    dp->refValue() = dirRefV_[patchi];
                    dp->refGrad() = dirRefG_[patchi];
                    dp->valueFraction() = dirVF_[patchi];
                }
                auto* gp =
                    dynamic_cast<fixedGradientFvPatchField<Type>*>
                    (&bf[patchi]);
                if (gp)
                {
                    gp->gradient() = fixGrad_[patchi];
                }
            }
        }
    }

    static void get
    (
        const FieldType& g,
        Field<Type>& c,
        List<Field<Type>>& b
    )
    {
        c = g.primitiveField();
        b.setSize(g.boundaryField().size());
        forAll(b, patchi)
        {
            b[patchi] = g.boundaryField()[patchi];
        }
    }

    static void put
    (
        FieldType& g,
        const Field<Type>& c,
        const List<Field<Type>>& b
    )
    {
        g.primitiveFieldRef() = c;
        auto& bf = g.boundaryFieldRef();
        forAll(bf, patchi)
        {
            bf[patchi] == b[patchi];
        }
    }

    static bool sameBits(const Field<Type>& a, const Field<Type>& b)
    {
        return
            a.size() == b.size()
         && (
                a.empty()
             || std::memcmp(a.cdata(), b.cdata(), a.size()*sizeof(Type)) == 0
            );
    }

    static bool same
    (
        const FieldType& g,
        const Field<Type>& c,
        const List<Field<Type>>& b
    )
    {
        if (!sameBits(g.primitiveField(), c))
        {
            return false;
        }
        forAll(b, patchi)
        {
            if (!sameBits(g.boundaryField()[patchi], b[patchi]))
            {
                return false;
            }
        }
        return true;
    }

    //- IOobject of the restart copy
    IOobject restartIO(const IOobjectOption::readOption r) const
    {
        return IOobject
        (
            "fsR_" + tag_,
            f_.time().timeName(),
            f_.db(),
            r,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        );
    }

public:

    //- tag: unique name of the restart copy; withOld: also keep the
    //  old-time level (stored now, see take())
    fsFieldSnap(FieldType& f, const word& tag, const bool withOld = true)
    :
        f_(f),
        tag_(tag),
        withOld_(withOld),
        hasOld_(false)
    {}

    const word& name() const
    {
        return tag_;
    }

    const FieldType& field() const
    {
        return f_;
    }

    //- Copy the field. When it keeps an old-time level, oldTime() is called
    //  first: in a new time index this stores the current (level n) value,
    //  the same value the first access of the pass would store.
    void take()
    {
        hasOld_ = false;

        if (withOld_ && f_.nOldTimes())
        {
            f_.oldTime();
            hasOld_ = true;
            get(f_.oldTime(), old_, oldB_);
        }

        get(f_, cur_, curB_);
        getPatchMembers();
    }

    void restore()
    {
        put(f_, cur_, curB_);
        putPatchMembers();

        if (hasOld_)
        {
            put(f_.oldTime(), old_, oldB_);
        }
    }

    //- Bitwise equal to the snapshot (current and old-time level)
    bool same() const
    {
        if (!same(f_, cur_, curB_))
        {
            return false;
        }
        if (hasOld_ && !same(f_.oldTime(), old_, oldB_))
        {
            return false;
        }
        return true;
    }

    //- Write the current values (internal and patch values) as fsR_<tag>
    //  with calculated patches
    void writeRestart() const
    {
        FieldType tmpF
        (
            restartIO(IOobject::NO_READ),
            f_.mesh(),
            dimensioned<Type>(f_.dimensions(), Zero),
            fvPatchFieldBase::calculatedType()
        );
        tmpF == f_;
        tmpF.write();
    }

    //- Read fsR_<tag> of the current time, if present, into the field
    bool readRestart()
    {
        IOobject io(restartIO(IOobject::MUST_READ));
        if (!io.template typeHeaderOk<FieldType>(true))
        {
            return false;
        }
        FieldType tmpF(io, f_.mesh());
        f_ == tmpF;
        return true;
    }
};


//- A set of snapshots of one field type
template<class Type, template<class> class PatchField, class GeoMesh>
class fsSnapSet
{
    PtrList<fsFieldSnap<Type, PatchField, GeoMesh>> snaps_;

public:

    typedef GeometricField<Type, PatchField, GeoMesh> FieldType;

    void add(FieldType& f, const word& tag, const bool withOld = true)
    {
        snaps_.append
        (
            new fsFieldSnap<Type, PatchField, GeoMesh>(f, tag, withOld)
        );
    }

    //- Every registered field of this type, except old-time copies
    //  (name ending _0) and the names in skip
    void addAll(objectRegistry& db, const wordHashSet& skip)
    {
        HashTable<FieldType*> flds(db.lookupClass<FieldType>());
        for (const word& n : flds.sortedToc())
        {
            if (n.ends_with("_0") || skip.found(n))
            {
                continue;
            }
            add(*flds[n], n);
        }
    }

    bool has(const word& tag) const
    {
        forAll(snaps_, i)
        {
            if (snaps_[i].name() == tag)
            {
                return true;
            }
        }
        return false;
    }

    void take()
    {
        forAll(snaps_, i)
        {
            snaps_[i].take();
        }
    }

    void restore()
    {
        forAll(snaps_, i)
        {
            snaps_[i].restore();
        }
    }

    //- Name of the first field that differs from its snapshot ("" if none)
    word firstDiff() const
    {
        forAll(snaps_, i)
        {
            if (!snaps_[i].same())
            {
                return snaps_[i].name();
            }
        }
        return word::null;
    }

    //- Names of every field that differs from its snapshot
    wordList diffNames() const
    {
        DynamicList<word> d;
        forAll(snaps_, i)
        {
            if (!snaps_[i].same())
            {
                d.append(snaps_[i].name());
            }
        }
        return wordList(std::move(d));
    }

    //- A second set over the same fields (for the pass-to-pass compare)
    void copyLayout(fsSnapSet& other) const
    {
        forAll(snaps_, i)
        {
            other.snaps_.append
            (
                new fsFieldSnap<Type, PatchField, GeoMesh>
                (
                    const_cast<FieldType&>(snaps_[i].field()),
                    snaps_[i].name(),
                    false
                )
            );
        }
    }

    void writeRestart() const
    {
        forAll(snaps_, i)
        {
            snaps_[i].writeRestart();
        }
    }

    //- Read every restart copy present; returns the number read
    label readRestart()
    {
        label n = 0;
        forAll(snaps_, i)
        {
            if (snaps_[i].readRestart())
            {
                ++n;
            }
        }
        return n;
    }

    wordList names() const
    {
        wordList w(snaps_.size());
        forAll(snaps_, i)
        {
            w[i] = snaps_[i].name();
        }
        return w;
    }

    label size() const
    {
        return snaps_.size();
    }
};

} // End namespace Foam

#endif
