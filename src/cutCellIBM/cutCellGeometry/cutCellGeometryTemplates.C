#include "cutCellGeometry.H"
#include "surfaceInterpolate.H"
#include "fvcSurfaceIntegrate.H"
#include "convectionScheme.H"
#include "gaussConvectionScheme.H"
#include "boundedConvectionScheme.H"
#include "fvmSup.H"
#include "upwind.H"
#include "syncTools.H"
#include "PstreamBuffers.H"
#include "Map.H"

namespace Foam
{
namespace cutCellGeometryDetail
{
    // The value on a free-slip wall for fluidGrad, as on a slip or symmetry
    // patch: zero normal gradient for a scalar (or any other type), and for
    // the velocity the wall velocity w plus the tangential part of the cell
    // velocity relative to it (n the wall normal)
    template<class Type>
    inline Type slipWallValue(const Type& v, const Type&, const vector&)
    {
        return v;
    }

    inline vector slipWallValue(const vector& v, const vector& w, const vector& n)
    {
        const vector r(v - w);
        return w + r - (r & n)*n;
    }
}
}

template<class Type>
void Foam::cutCellGeometry::zeroSolid
(
    GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    Field<Type>& fI = f.primitiveFieldRef();
    for (const label celli : solidCells_)
    {
        fI[celli] = Zero;
    }
    f.correctBoundaryConditions();
}


template<class Type>
bool Foam::cutCellGeometry::emptyComponent(const direction cmpt) const
{
    if constexpr (pTraits<Type>::rank == 0)
    {
        return false;
    }
    else
    {
        return component(mesh_.template validComponents<Type>(), cmpt) == -1;
    }
}


template<class Type>
Foam::tmp<Foam::GeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::cutCellGeometry::snGradCorrection
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    typedef GeometricField<Type, fvsPatchField, surfaceMesh> SurfaceField;

    tmp<SurfaceField> tcorr
    (
        new SurfaceField
        (
            IOobject
            (
                "cutCellSnGradCorr(" + vf.name() + ')',
                vf.instance(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensioned<Type>(vf.dimensions()/dimLength, Zero)
        )
    );
    SurfaceField& corr = tcorr.ref();
    corr.setOriented();

    if (!secondOrder_)
    {
        return tcorr;
    }

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceVectorField& Sf = mesh_.Sf();
    const surfaceScalarField& magSf = mesh_.magSf();
    const volVectorField& C = mesh_.C();
    const surfaceVectorField& Cf = mesh_.Cf();
    const vectorField& off = valueOffset_.primitiveField();

    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; ++cmpt)
    {
        const tmp<volScalarField> tvc(vf.component(cmpt));
        const volScalarField& vc = tvc();
        const tmp<volVectorField> tg(lsqGrad(vc, true));
        const volVectorField& g = tg();

        surfaceScalarField c
        (
            IOobject("c", vf.instance(), mesh_),
            mesh_,
            dimensionedScalar(vf.dimensions()/dimLength, Zero)
        );

        // Only the faces where the bracket does not vanish (snGradFaces_;
        // on the other open faces d is parallel to n, n.d = 1/cutDeltaCoeffs)
        for (const label facei : snGradFaces_)
        {
            const vector n(Sf[facei]/magSf[facei]);
            const vector& d = dCentroid_[facei];
            const vector gf(0.5*(g[own[facei]] + g[nei[facei]]));
            c[facei] = (gf & n) - (gf & d)*cutDeltaCoeffs_[facei];
        }
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& fvp = mesh_.boundary()[patchi];
            if (!fvp.coupled())
            {
                // A fixed value on a cut face is the value at its wet-face
                // centroid x'_f, the cell value is at its value point x_v:
                // the boundary condition differences them over the mesh
                // delta (cell centre to face centre), n.d_mesh. With
                // d = x'_f - x_v the gradient is
                //   (v_b - v_P - g_P.(d - (n.d) n))/(n.d)
                if (!vf.boundaryField()[patchi].fixesValue()) continue;
                const labelUList& fc = fvp.faceCells();
                const fvsPatchScalarField& tp = theta_.boundaryField()[patchi];
                const fvsPatchVectorField& Sfp = Sf.boundaryField()[patchi];
                const fvsPatchScalarField& magSfp = magSf.boundaryField()[patchi];
                const fvsPatchVectorField& Cfp = Cf.boundaryField()[patchi];
                const fvsPatchVectorField& wop =
                    wetFaceOffset_.boundaryField()[patchi];
                const scalarField& dcMesh = fvp.deltaCoeffs();
                const scalarField& vb = vc.boundaryField()[patchi];
                fvsPatchScalarField& cp = c.boundaryFieldRef()[patchi];
                forAll(fvp, i)
                {
                    const label o = fc[i];
                    if (tp[i] <= 0 || solidCells_.test(o)) continue;
                    if (tp[i] >= 1 && magSqr(off[o]) == 0) continue;
                    const vector n(Sfp[i]/magSfp[i]);
                    const vector d(Cfp[i] + wop[i] - C[o] - off[o]);
                    const scalar nd = max(n & d, 0.1/dcMesh[i]);
                    cp[i] =
                        (vb[i] - vc[o])*(1.0/nd - dcMesh[i])
                      - (g[o] & (d - (n & d)*n))/nd;
                }
                continue;
            }
            const labelUList& fc = fvp.faceCells();
            const vectorField gN(g.boundaryField()[patchi].patchNeighbourField());
            const fvsPatchVectorField& dp = dCentroid_.boundaryField()[patchi];
            const fvsPatchScalarField& dcp = cutDeltaCoeffs_.boundaryField()[patchi];
            const fvsPatchVectorField& Sfp = Sf.boundaryField()[patchi];
            const fvsPatchScalarField& magSfp = magSf.boundaryField()[patchi];
            fvsPatchScalarField& cp = c.boundaryFieldRef()[patchi];
            for (const label i : snGradPatchFaces_[patchi])
            {
                const vector n(Sfp[i]/magSfp[i]);
                const vector gf(0.5*(g[fc[i]] + gN[i]));
                cp[i] = (gf & n) - (gf & dp[i])*dcp[i];
            }
        }

        corr.replace(cmpt, c);
    }

    return tcorr;
}


template<class Type>
Foam::tmp<Foam::fvMatrix<Type>> Foam::cutCellGeometry::convection
(
    const surfaceScalarField& phi,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const volScalarField* nu
) const
{
    const word name("div(" + phi.name() + ',' + vf.name() + ')');
    if (!ibmConvection_)
    {
        return fv::convectionScheme<Type>::New
        (
            mesh_, phi, mesh_.divScheme(name)
        )().fvmDiv(phi, vf);
    }
    const tmp<surfaceScalarField> tphiC(convectionFlux(phi));
    const surfaceScalarField& phiC = tphiC();
    const surfaceScalarField phiR(phi - phiC);
    const tmp<fv::convectionScheme<Type>> tcs
    (
        fv::convectionScheme<Type>::New(mesh_, phiR, mesh_.divScheme(name))
    );
    tmp<fvMatrix<Type>> tm(tcs().fvmDiv(phiR, vf));
    tm.ref() += fv::gaussConvectionScheme<Type>
    (
        mesh_, phiC,
        tmp<surfaceInterpolationScheme<Type>>(new upwind<Type>(mesh_, phiC))
    ).fvmDiv(phiC, vf);
    // a bounded case scheme removes div(phi) vf of the whole flux
    if (isA<fv::boundedConvectionScheme<Type>>(tcs()))
    {
        tm.ref() -= fvm::Sp(fvc::surfaceIntegrate(phiC), vf);
    }
    tm.ref() += fvc::surfaceIntegrate(convectionCorrection(phiC, vf, nu));
    return tm;
}


template<class Type>
Foam::tmp<Foam::GeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::cutCellGeometry::convectionCorrection
(
    const surfaceScalarField& phiC,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const volScalarField* nu
) const
{
    typedef GeometricField<Type, fvsPatchField, surfaceMesh> SurfaceField;

    tmp<SurfaceField> tcorr
    (
        new SurfaceField
        (
            IOobject
            (
                "ibmConvectionCorr(" + vf.name() + ')',
                vf.instance(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensioned<Type>(phiC.dimensions()*vf.dimensions(), Zero)
        )
    );
    SurfaceField& corr = tcorr.ref();

    const direction nCmpt = pTraits<Type>::nComponents;
    PtrList<volVectorField> g(nCmpt);
    for (direction cmpt = 0; cmpt < nCmpt; ++cmpt)
    {
        g.set(cmpt, lsqGrad(vf.component(cmpt), true).ptr());
    }

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const volVectorField& C = mesh_.C();
    const surfaceVectorField& Cf = mesh_.Cf();
    const vectorField& off = valueOffset_.primitiveField();

    // Wall cells with a wall function: the wall law across the wall (velocity)
    wallProfileData prof;
    if (nu && ibmConvectionWallLaw_)
    {
        wallProfile(vf, *nu, prof);
    }
    const bool law = prof.valid();

    // Value of cell c (value point x_c + off_c) extrapolated to the point x
    auto extrapolate = [&]
    (
        const Type& v, const label c, const vector& r
    )
    {
        Type e(v);
        for (direction cmpt = 0; cmpt < nCmpt; ++cmpt)
        {
            setComponent(e, cmpt) += g[cmpt][c] & r;
        }
        return e;
    };

    forAll(own, facei)
    {
        if (phiC[facei] == 0)
        {
            continue;
        }
        const label u = (phiC[facei] > 0) ? own[facei] : nei[facei];
        const vector r(Cf[facei] + wetFaceOffset_[facei] - C[u] - off[u]);
        Type e(extrapolate(vf[u], u, r));
        if (law && prof.w()[u] > 0)
        {
            e = wallProfileValue
            (
                e, vf[u], r, prof.n()[u], prof.Ub()[u], dWall_[u],
                prof.uTau()[u], prof.w()[u], (*nu)[u]
            );
        }
        corr[facei] = phiC[facei]*(e - vf[u]);
    }

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& fvp = mesh_.boundary()[patchi];
        if (!fvp.coupled()) continue;
        const labelUList& fc = fvp.faceCells();
        const Field<Type> vN(vf.boundaryField()[patchi].patchNeighbourField());
        const vectorField offN
        (
            valueOffset_.boundaryField()[patchi].patchNeighbourField()
        );
        PtrList<vectorField> gN(nCmpt);
        for (direction cmpt = 0; cmpt < nCmpt; ++cmpt)
        {
            gN.set
            (
                cmpt,
                new vectorField(g[cmpt].boundaryField()[patchi].patchNeighbourField())
            );
        }
        const vectorField d(fvp.delta());
        const fvsPatchScalarField& php = phiC.boundaryField()[patchi];
        const fvsPatchVectorField& Cfp = Cf.boundaryField()[patchi];
        const fvsPatchVectorField& wop = wetFaceOffset_.boundaryField()[patchi];
        fvsPatchField<Type>& cp = corr.boundaryFieldRef()[patchi];
        scalarField uTauN, wN, yN, nuN;
        vectorField nN, UbN;
        if (law)
        {
            uTauN = prof.uTau().boundaryField()[patchi].patchNeighbourField();
            wN = prof.w().boundaryField()[patchi].patchNeighbourField();
            yN = dWall_.boundaryField()[patchi].patchNeighbourField();
            nuN = nu->boundaryField()[patchi].patchNeighbourField();
            nN = prof.n().boundaryField()[patchi].patchNeighbourField();
            UbN = prof.Ub().boundaryField()[patchi].patchNeighbourField();
        }
        forAll(fvp, i)
        {
            const label c = fc[i];
            if (php[i] == 0) continue;
            const point xf(Cfp[i] + wop[i]);
            Type v, vU;
            if (php[i] > 0)
            {
                vU = vf[c];
                const vector r(xf - C[c] - off[c]);
                v = extrapolate(vf[c], c, r);
                if (law && prof.w()[c] > 0)
                {
                    v = wallProfileValue
                    (
                        v, vf[c], r, prof.n()[c], prof.Ub()[c], dWall_[c],
                        prof.uTau()[c], prof.w()[c], (*nu)[c]
                    );
                }
            }
            else
            {
                vU = vN[i];
                const vector r(xf - (C[c] + d[i]) - offN[i]);
                v = vN[i];
                for (direction cmpt = 0; cmpt < nCmpt; ++cmpt)
                {
                    setComponent(v, cmpt) += gN[cmpt][i] & r;
                }
                if (law && wN[i] > 0)
                {
                    v = wallProfileValue
                    (
                        v, vN[i], r, nN[i], UbN[i], yN[i], uTauN[i], wN[i],
                        nuN[i]
                    );
                }
            }
            cp[i] = php[i]*(v - vU);
        }
    }

    return tcorr;
}


template<class Type>
Foam::tmp
<
    Foam::GeometricField
    <
        typename Foam::outerProduct<Foam::vector, Type>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::cutCellGeometry::fluidGrad
(
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const Field<Type>& wallValue
) const
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef GeometricField<GradType, fvPatchField, volMesh> GradField;

    tmp<GradField> tg
    (
        new GradField
        (
            IOobject
            (
                "fluidGrad(" + vf.name() + ')',
                vf.instance(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensioned<GradType>(vf.dimensions()/dimLength, Zero),
            "zeroGradient"
        )
    );
    Field<GradType>& gI = tg.ref().primitiveFieldRef();

    const tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> tvff
    (
        fvc::interpolate(vf)
    );
    const GeometricField<Type, fvsPatchField, surfaceMesh>& vff = tvff();
    const surfaceVectorField& Sf = mesh_.Sf();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    forAll(own, facei)
    {
        const GradType v(theta_[facei]*(Sf[facei]*vff[facei]));
        gI[own[facei]] += v;
        gI[nei[facei]] -= v;
    }
    forAll(mesh_.boundary(), patchi)
    {
        const labelUList& fc = mesh_.boundary()[patchi].faceCells();
        const fvsPatchScalarField& tp = theta_.boundaryField()[patchi];
        const fvsPatchVectorField& Sfp = Sf.boundaryField()[patchi];
        const fvsPatchField<Type>& vfp = vff.boundaryField()[patchi];
        forAll(tp, i)
        {
            gI[fc[i]] += tp[i]*(Sfp[i]*vfp[i]);
        }
    }

    // Wall value through closure: sum_f theta_f Sf + Sw = 0, so a uniform
    // field equal to the wall value has zero gradient. On a free-slip wall
    // the given value is replaced by the slip value of the cell (a scalar:
    // zero normal gradient; the velocity: its tangential part relative to
    // the given wall velocity): the Dirichlet value of a no-slip wall there
    // gave the turbulence models a wall vorticity U/d and a nuTilda
    // gradient that do not exist, and SA production ran away (V16
    // free-slip lead/trail, finding 23)
    const vectorField& Sw = Sw_.primitiveField();
    const scalarField& V = mesh_.V();
    const Field<Type>& vfI = vf.primitiveField();
    forAll(gI, celli)
    {
        if (alpha_[celli] > 0)
        {
            Type w(wallValue[celli]);
            const label bodyi = cellBody_[celli];
            if
            (
                bodyi >= 0 && bodyi < bodies_.size()
             && bodies_[bodyi].wall() == ibmBody::FREESLIP
             && magSqr(Sw[celli]) > 0
            )
            {
                w = cutCellGeometryDetail::slipWallValue
                (
                    vfI[celli], w, Sw[celli]/mag(Sw[celli])
                );
            }
            gI[celli] = (gI[celli] + Sw[celli]*w)/(alpha_[celli]*V[celli]);
        }
        else
        {
            gI[celli] = Zero;
        }
    }

    tg.ref().correctBoundaryConditions();
    return tg;
}


template<class Type>
void Foam::cutCellGeometry::groupSum(UList<Type>& f) const
{
    List<Type> s(slotGroup_.size(), Zero);
    forAll(groupSlot_, celli)
    {
        if (groupSlot_[celli] >= 0) s[groupSlot_[celli]] += f[celli];
    }

    groupSlotSum(s);

    forAll(groupSlot_, celli)
    {
        if (groupSlot_[celli] >= 0) f[celli] = s[groupSlot_[celli]];
    }
}


template<class Type>
void Foam::cutCellGeometry::groupSlotSum(List<Type>& s) const
{
    if (Pstream::parRun())
    {
        // Partial sums to the processor of the master, which adds them in
        // processor order, then the totals back
        PstreamBuffers toMaster(Pstream::commsTypes::nonBlocking);
        forAll(sendSlots_, proci)
        {
            if (sendSlots_[proci].size())
            {
                UOPstream os(proci, toMaster);
                os << List<Type>(UIndirectList<Type>(s, sendSlots_[proci]));
            }
        }
        toMaster.finishedSends();
        forAll(recvSlots_, proci)
        {
            if (recvSlots_[proci].size())
            {
                UIPstream is(proci, toMaster);
                const List<Type> v(is);
                forAll(v, k)
                {
                    s[recvSlots_[proci][k]] += v[k];
                }
            }
        }

        PstreamBuffers fromMaster(Pstream::commsTypes::nonBlocking);
        forAll(recvSlots_, proci)
        {
            if (recvSlots_[proci].size())
            {
                UOPstream os(proci, fromMaster);
                os << List<Type>(UIndirectList<Type>(s, recvSlots_[proci]));
            }
        }
        fromMaster.finishedSends();
        forAll(sendSlots_, proci)
        {
            if (sendSlots_[proci].size())
            {
                UIPstream is(proci, fromMaster);
                const List<Type> v(is);
                forAll(v, k)
                {
                    s[sendSlots_[proci][k]] = v[k];
                }
            }
        }
    }
}


template<class Type>
void Foam::cutCellGeometry::fillUncovered
(
    GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    if (!moving_ || solidOld_.size() != mesh_.nCells())
    {
        return;
    }

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    Field<Type>& fI = f.primitiveFieldRef();

    // Known: fluid before and now; to fill: fluid now, solid before
    boolList known(mesh_.nCells(), false);
    label nFill = 0;
    forAll(known, celli)
    {
        if (solidCells_.test(celli)) continue;
        known[celli] = !solidOld_.test(celli);
        if (!known[celli]) ++nFill;
    }
    if (returnReduce(nFill, sumOp<label>()) == 0)
    {
        return;
    }

    for (label layer = 0; layer < 10; ++layer)
    {
        f.correctBoundaryConditions();
        boolList nbrKnown;
        syncTools::swapBoundaryCellList(mesh_, known, nbrKnown);

        Field<Type> sum(fI.size(), Zero);
        labelList n(fI.size(), 0);
        forAll(own, facei)
        {
            if (theta_[facei] <= 0) continue;
            const label o = own[facei], nb = nei[facei];
            if (known[o] && !known[nb]) { sum[nb] += fI[o]; ++n[nb]; }
            if (known[nb] && !known[o]) { sum[o] += fI[nb]; ++n[o]; }
        }
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& fvp = mesh_.boundary()[patchi];
            if (!fvp.coupled()) continue;
            const labelUList& fc = fvp.faceCells();
            const fvsPatchScalarField& tp = theta_.boundaryField()[patchi];
            const Field<Type> fN(f.boundaryField()[patchi].patchNeighbourField());
            forAll(fvp, i)
            {
                const label bFacei = fvp.start() + i - mesh_.nInternalFaces();
                if (tp[i] > 0 && nbrKnown[bFacei] && !known[fc[i]])
                {
                    sum[fc[i]] += fN[i];
                    ++n[fc[i]];
                }
            }
        }

        label nLeft = 0;
        forAll(known, celli)
        {
            if (solidCells_.test(celli) || known[celli]) continue;
            if (n[celli] > 0)
            {
                fI[celli] = sum[celli]/n[celli];
                known[celli] = true;
            }
            else
            {
                ++nLeft;
            }
        }
        if (returnReduce(nLeft, sumOp<label>()) == 0)
        {
            break;
        }
    }
    f.correctBoundaryConditions();
}


template<class Type>
void Foam::cutCellGeometry::correctOldContent
(
    fvMatrix<Type>& eqn,
    const GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    if
    (
        !crossingCorrection_
     || !moving_
     || alphaPrev_.size() != mesh_.nCells()
     || alphaPrevPrev_.size() != mesh_.nCells()
    )
    {
        return;
    }

    const word schemeName
    (
        mesh_.ddtScheme("ddt(" + alpha_.name() + ',' + f.name() + ')')
    );
    const bool backward = (schemeName == "backward");
    if (!backward && schemeName != "Euler")
    {
        static bool warned = false;
        if (!warned)
        {
            WarningInFunction
                << "crossingCorrection is implemented for the Euler and "
                << "backward schemes, not " << schemeName << endl;
            warned = true;
        }
        return;
    }

    // Coefficients of the old levels (backwardDdtScheme; Euler: c0 = 1)
    const scalar dt = mesh_.time().deltaTValue();
    scalar c0 = 1, c00 = 0;
    if (backward)
    {
        const scalar dt0 =
            (f.oldTime().timeIndex() == f.oldTime().oldTime().timeIndex())
          ? GREAT
          : mesh_.time().deltaT0Value();
        c00 = dt*dt/(dt0*(dt + dt0));
        c0 = 1 + dt/(dt + dt0) + c00;
    }

    Field<Type>& src = eqn.source();
    const scalarField& V = mesh_.V();

    auto add = [](auto& map, const label key, const auto& value)
    {
        auto iter = map.find(key);
        if (iter.good())
        {
            *iter += value;
        }
        else
        {
            map.insert(key, value);
        }
    };

    auto level = [&]
    (
        const scalarField& alphaTrue,
        const scalarField& alphaEff,
        const Field<Type>& f0,
        const labelList& statusOld,
        const labelList* statusMidPtr,
        const scalar coeff,
        const char* name
    )
    {
        const labelList id(crossingClusters(statusOld, statusMidPtr));

        // Per cluster: the old fluid of the dying cells (solid now) and of
        // all cells, with their old values; the volume balance
        Map<scalar> wD, wO, bal, vol;
        Map<Type> fD, fO;
        forAll(id, celli)
        {
            const label k = id[celli];
            if (k < 0) continue;
            const scalar a = alphaTrue[celli]*V[celli];
            if (solidCells_.test(celli))
            {
                if (a > 0)
                {
                    add(wD, k, a);
                    add(fD, k, Type(a*f0[celli]));
                    add(bal, k, a);
                }
            }
            else
            {
                add(bal, k, (alphaTrue[celli] - alphaEff[celli])*V[celli]);
            }
            if (a > 0)
            {
                add(wO, k, a);
                add(fO, k, Type(a*f0[celli]));
            }
            add(vol, k, V[celli]);
        }
        #if (OPENFOAM >= 2212)
        Pstream::mapCombineReduce(wD, plusEqOp<scalar>());
        Pstream::mapCombineReduce(wO, plusEqOp<scalar>());
        Pstream::mapCombineReduce(bal, plusEqOp<scalar>());
        Pstream::mapCombineReduce(vol, plusEqOp<scalar>());
        Pstream::mapCombineReduce(fD, plusEqOp<Type>());
        Pstream::mapCombineReduce(fO, plusEqOp<Type>());
        #else
        Pstream::mapCombineGather(wD, plusEqOp<scalar>());
        Pstream::mapCombineScatter(wD);
        Pstream::mapCombineGather(wO, plusEqOp<scalar>());
        Pstream::mapCombineScatter(wO);
        Pstream::mapCombineGather(bal, plusEqOp<scalar>());
        Pstream::mapCombineScatter(bal);
        Pstream::mapCombineGather(vol, plusEqOp<scalar>());
        Pstream::mapCombineScatter(vol);
        Pstream::mapCombineGather(fD, plusEqOp<Type>());
        Pstream::mapCombineScatter(fD);
        Pstream::mapCombineGather(fO, plusEqOp<Type>());
        Pstream::mapCombineScatter(fO);
        #endif

        // The value the cluster's mismatch is credited with
        Map<Type> fbar;
        forAllConstIters(vol, iter)
        {
            const label k = iter.key();
            const scalar wd = wD.lookup(k, 0);
            const scalar wo = wO.lookup(k, 0);
            if (wd > VSMALL)
            {
                fbar.insert(k, fD[k]/wd);
            }
            else if (wo > VSMALL)
            {
                fbar.insert(k, fO[k]/wo);
            }
        }

        label nCorrected = 0;
        forAll(id, celli)
        {
            const label k = id[celli];
            if (k < 0 || solidCells_.test(celli) || !fbar.found(k)) continue;
            const scalar delta = alphaTrue[celli] - alphaEff[celli];
            src[celli] += (coeff/dt)*V[celli]*delta*(f0[celli] - fbar[k]);
            ++nCorrected;
        }
        reduce(nCorrected, sumOp<label>());

        // Volume balance of the clusters (dying old fluid + mismatch of the
        // live cells), relative to the cluster volume: zero to the sampling
        // of the fractions and O(dt^2) if the cluster holds the crossing
        scalar maxBal = 0;
        forAllConstIters(bal, iter)
        {
            maxBal = max(maxBal, mag(iter.val())/max(vol[iter.key()], VSMALL));
        }
        if (vol.size())
        {
            Info<< "    crossing correction " << f.name() << " (" << name
                << "): " << vol.size() << " clusters, " << nCorrected
                << " cells, largest volume balance " << maxBal << endl;
        }
    };

    level
    (
        alphaPrev_,
        alpha_.oldTime().primitiveField(),
        f.oldTime().primitiveField(),
        statusPrev_,
        nullptr,
        c0,
        "n"
    );
    if (backward && c00 > 0)
    {
        level
        (
            alphaPrevPrev_,
            alpha_.oldTime().oldTime().primitiveField(),
            f.oldTime().oldTime().primitiveField(),
            statusPrevPrev_,
            &statusPrev_,
            -c00,
            "n-1"
        );
    }
}


template<class Type>
Foam::tmp<Foam::scalarField>
Foam::cutCellGeometry::coupledDiag(const fvMatrix<Type>& eqn) const
{
    tmp<scalarField> td(new scalarField(eqn.diag()));
    scalarField& d = td.ref();
    forAll(mesh_.boundary(), patchi)
    {
        if (!mesh_.boundary()[patchi].coupled()) continue;
        const labelUList& fc = mesh_.boundary()[patchi].faceCells();
        const Field<Type>& ic = eqn.internalCoeffs()[patchi];
        forAll(fc, i)
        {
            d[fc[i]] += cmptAv(ic[i]);
        }
    }
    return td;
}


template<class Type>
void Foam::cutCellGeometry::linkCells
(
    fvMatrix<Type>& eqn,
    const bool groupUniform
) const
{
    if (mergeAlpha_ <= 0)
    {
        return;
    }

    if (groupUniform)
    {
        // The residual A psi - b of every group cell at the current psi,
        // less its volume share of the residual of its group, added to the
        // source: a psi uniform in the groups that satisfies the merged
        // equations then satisfies every linked row (the sum over a group is
        // unchanged and the penalty carries nothing)
        const scalarField& V = mesh_.V();
        const Field<Type> r((eqn & eqn.psi())().primitiveField()*V);
        Field<Type> rGroup(r.size(), Zero);
        scalarField vol(r.size(), Zero);
        forAll(linkGroup_, celli)
        {
            if (linkGroup_[celli] < 0) continue;
            rGroup[celli] = r[celli];
            vol[celli] = V[celli];
        }
        groupSum(rGroup);
        groupSum(vol);
        Field<Type>& source = eqn.source();
        forAll(linkGroup_, celli)
        {
            if (linkGroup_[celli] < 0) continue;
            source[celli] += r[celli] - V[celli]/vol[celli]*rGroup[celli];
        }
    }

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    scalarField& diag = eqn.diag();
    const bool symmetric = eqn.symmetric();
    scalarField& upper = eqn.upper();
    scalarField* lowerPtr = symmetric ? nullptr : &eqn.lower();

    // The conductances from the diagonal before linking (independent of the
    // order of the links, and of the decomposition), and that of the cell
    // across the coupled faces
    const scalarField diag0(coupledDiag(eqn));
    scalarField nbrDiag0;
    syncTools::swapBoundaryCellList(mesh_, diag0, nbrDiag0);

    // A conductance with the sign of the diagonal (positive for -laplacian,
    // negative for the pressure laplacian)
    auto conductance = [&](const scalar dO, const scalar dN, scalar& sgn)
    {
        sgn = (dO + dN >= 0) ? 1 : -1;
        return mergePenalty_*max(mag(dO), mag(dN));
    };

    forAll(linkFace_, celli)
    {
        const label facei = linkFace_[celli];
        if (facei < 0 || facei >= mesh_.nInternalFaces()) continue;
        const label other = (own[facei] == celli) ? nei[facei] : own[facei];
        scalar sgn;
        const scalar c = conductance(diag0[celli], diag0[other], sgn);
        diag[celli] += sgn*c;
        diag[other] += sgn*c;
        upper[facei] -= sgn*c;
        if (lowerPtr)
        {
            (*lowerPtr)[facei] -= sgn*c;
        }
    }

    // Links over coupled faces: each side adds the conductance to its own
    // row (internalCoeffs to the diagonal, -boundaryCoeffs is the
    // off-diagonal coefficient of the cell across), as the coupled patches
    // of gaussLaplacianScheme
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& fvp = mesh_.boundary()[patchi];
        if (!fvp.coupled()) continue;
        const labelUList& fc = fvp.faceCells();
        Field<Type>& ic = eqn.internalCoeffs()[patchi];
        Field<Type>& bc = eqn.boundaryCoeffs()[patchi];
        forAll(fvp, i)
        {
            const label bFacei = fvp.start() + i - mesh_.nInternalFaces();
            if (!boundaryLink_[bFacei]) continue;
            scalar sgn;
            const scalar c =
                conductance(diag0[fc[i]], nbrDiag0[bFacei], sgn);
            ic[i] += sgn*c*pTraits<Type>::one;
            bc[i] += sgn*c*pTraits<Type>::one;
        }
    }
}


template<class Type>
void Foam::cutCellGeometry::groupAverage(Field<Type>& f) const
{
    if (mergeAlpha_ <= 0)
    {
        return;
    }

    const scalarField& alpha = alpha_.primitiveField();
    const scalarField& V = mesh_.V();
    Field<Type> sum(f.size(), Zero);
    scalarField vol(f.size(), Zero);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] < 0) continue;
        sum[celli] = alpha[celli]*V[celli]*f[celli];
        vol[celli] = alpha[celli]*V[celli];
    }
    groupSum(sum);
    groupSum(vol);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] >= 0 && vol[celli] > 0)
        {
            f[celli] = sum[celli]/vol[celli];
        }
    }
}


template<class Type>
void Foam::cutCellGeometry::groupMean
(
    GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    if (mergeAlpha_ <= 0)
    {
        return;
    }

    const scalarField& V = mesh_.V();
    Field<Type>& fI = f.primitiveFieldRef();
    Field<Type> sum(fI.size(), Zero);
    scalarField vol(fI.size(), Zero);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] < 0) continue;
        sum[celli] = V[celli]*fI[celli];
        vol[celli] = V[celli];
    }
    groupSum(sum);
    groupSum(vol);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] >= 0)
        {
            fI[celli] = sum[celli]/vol[celli];
        }
    }
    f.correctBoundaryConditions();
}


template<class Type>
void Foam::cutCellGeometry::mergeA
(
    const fvMatrix<Type>& eqn,
    volScalarField& A
) const
{
    if (mergeAlpha_ <= 0)
    {
        return;
    }

    const scalarField& V = mesh_.V();
    const scalarField& upper = eqn.upper();
    const scalarField& lower = eqn.lower();
    scalarField& AI = A.primitiveFieldRef();
    scalarField sum(AI.size(), Zero);
    scalarField vol(AI.size(), Zero);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] < 0) continue;
        sum[celli] = V[celli]*AI[celli];
        vol[celli] = V[celli];
        const label facei = linkFace_[celli];
        if (facei >= 0 && facei < mesh_.nInternalFaces())
        {
            // The coefficients of the internal face drop out of the merged
            // diagonal (A_i holds -sum of the off-diagonals of its row)
            sum[celli] += upper[facei] + lower[facei];
        }
    }
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& fvp = mesh_.boundary()[patchi];
        if (!fvp.coupled()) continue;
        const labelUList& fc = fvp.faceCells();
        const Field<Type>& bc = eqn.boundaryCoeffs()[patchi];
        forAll(fvp, i)
        {
            if (boundaryLink_[fvp.start() + i - mesh_.nInternalFaces()])
            {
                // Each side: the off-diagonal of its own row, -boundaryCoeffs
                sum[fc[i]] -= cmptAv(bc[i]);
            }
        }
    }
    groupSum(sum);
    groupSum(vol);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] >= 0)
        {
            AI[celli] = sum[celli]/vol[celli];
        }
    }
    A.correctBoundaryConditions();
}


template<class Type>
void Foam::cutCellGeometry::mergeH
(
    const fvMatrix<Type>& eqn,
    GeometricField<Type, fvPatchField, volMesh>& H
) const
{
    if (mergeAlpha_ <= 0)
    {
        return;
    }

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const scalarField& V = mesh_.V();
    const scalarField& upper = eqn.upper();
    const scalarField& lower = eqn.lower();
    const GeometricField<Type, fvPatchField, volMesh>& psi = eqn.psi();
    const Field<Type>& psiI = psi.primitiveField();
    Field<Type>& HI = H.primitiveFieldRef();
    Field<Type> sum(HI.size(), Zero);
    scalarField vol(HI.size(), Zero);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] < 0) continue;
        sum[celli] = V[celli]*HI[celli];
        vol[celli] = V[celli];
        const label facei = linkFace_[celli];
        if (facei >= 0 && facei < mesh_.nInternalFaces())
        {
            // H_own holds -upper psi_nei, H_nei -lower psi_own: inside the
            // merged cell, not a coupling to a neighbour
            sum[celli] +=
                upper[facei]*psiI[nei[facei]] + lower[facei]*psiI[own[facei]];
        }
    }
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& fvp = mesh_.boundary()[patchi];
        if (!fvp.coupled()) continue;
        const labelUList& fc = fvp.faceCells();
        const Field<Type>& bc = eqn.boundaryCoeffs()[patchi];
        const Field<Type> psiN(psi.boundaryField()[patchi].patchNeighbourField());
        forAll(fvp, i)
        {
            if (boundaryLink_[fvp.start() + i - mesh_.nInternalFaces()])
            {
                // H holds +boundaryCoeffs psi_N on a coupled face
                sum[fc[i]] -= cmptMultiply(bc[i], psiN[i]);
            }
        }
    }
    groupSum(sum);
    groupSum(vol);
    forAll(linkGroup_, celli)
    {
        if (linkGroup_[celli] >= 0)
        {
            HI[celli] = sum[celli]/vol[celli];
        }
    }

    // fvMatrix::H() sets the components in the empty directions of a 2-D
    // case to zero (they are not solved for); the link-face terms above
    // must not bring them back: they would replace the zero H of a group
    // by its internal coupling, upper psi_nei + lower psi_own, which in a
    // group of a small cut cell without a wall coefficient (free slip)
    // made H/A exceed psi and amplified round-off of the pressure gradient
    // in that component without bound
    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; ++cmpt)
    {
        if (emptyComponent<Type>(cmpt))
        {
            HI.replace(cmpt, scalar(0));
        }
    }
    H.correctBoundaryConditions();
}


// ************************************************************************* //
