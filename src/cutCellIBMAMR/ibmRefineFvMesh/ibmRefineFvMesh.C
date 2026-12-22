#include "ibmRefineFvMesh.H"
#include "cutCellGeometry.H"
#include "polyTopoChange.H"
#include "surfaceFields.H"
#include "syncTools.H"
#include "wallDist.H"
#include "processorPolyPatch.H"
#include "emptyPolyPatch.H"
#include "mappedPatchBase.H"
#include "volFields.H"
#include "decompositionMethod.H"
#include "fvMeshDistribute.H"
#include "mapDistributePolyMesh.H"
#include "fvMeshTools.H"
#include "gradScheme.H"
#include "StringStream.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(ibmRefineFvMesh, 0);
    addToRunTimeSelectionTable(dynamicFvMesh, ibmRefineFvMesh, IOobject);
    addToRunTimeSelectionTable(dynamicFvMesh, ibmRefineFvMesh, doInit);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary Foam::ibmRefineFvMesh::coeffs() const
{
    return IOdictionary
    (
        IOobject
        (
            "dynamicMeshDict",
            time().constant(),
            *this,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE,
            false
        )
    ).optionalSubDict(typeName + "Coeffs");
}


Foam::cutCellGeometry& Foam::ibmRefineFvMesh::ibm() const
{
    const cutCellGeometry* ibmPtr =
        cfindObject<cutCellGeometry>("ibmProperties");
    if (!ibmPtr)
    {
        FatalErrorInFunction
            << typeName << " needs the cut-cell geometry (constant/"
            << "ibmProperties), constructed before the first update"
            << exit(FatalError);
    }
    return const_cast<cutCellGeometry&>(*ibmPtr);
}


Foam::scalarField Foam::ibmRefineFvMesh::cellRadius() const
{
    // Distances in the solved directions only: the thickness of a 2-D
    // mesh does not count
    vector mask(Zero);
    for (direction d = 0; d < vector::nComponents; ++d)
    {
        if (solutionD()[d] == 1) mask[d] = 1;
    }

    const pointField& pts = points();
    const vectorField& C = cellCentres();
    scalarField r(nCells(), Zero);
    forAll(r, celli)
    {
        for (const label pointi : cellPoints()[celli])
        {
            r[celli] = max(r[celli], mag(cmptMultiply(mask, pts[pointi] - C[celli])));
        }
    }
    return r;
}


bool Foam::ibmRefineFvMesh::regionField
(
    const word& name,
    scalarField& value
) const
{
    if (const auto* fp = cfindObject<volScalarField>(name))
    {
        value = fp->primitiveField();
        return true;
    }
    if (const auto* fp = cfindObject<volVectorField>(name))
    {
        value = mag(fp->primitiveField());
        return true;
    }
    if (const auto* fp = cfindObject<volSymmTensorField>(name))
    {
        value = mag(fp->primitiveField());
        return true;
    }
    if (const auto* fp = cfindObject<volTensorField>(name))
    {
        value = mag(fp->primitiveField());
        return true;
    }
    return false;
}


void Foam::ibmRefineFvMesh::dilate(labelList& level, const label nLayers) const
{
    const labelUList& own = faceOwner();
    const labelUList& nei = faceNeighbour();

    for (label layer = 0; layer < nLayers; ++layer)
    {
        labelList neiLevel;
        syncTools::swapBoundaryCellList(*this, level, neiLevel);

        labelList newLevel(level);
        forAll(nei, facei)
        {
            newLevel[own[facei]] = max(newLevel[own[facei]], level[nei[facei]]);
            newLevel[nei[facei]] = max(newLevel[nei[facei]], level[own[facei]]);
        }
        forAll(neiLevel, bFacei)
        {
            const label celli = own[bFacei + nInternalFaces()];
            newLevel[celli] = max(newLevel[celli], neiLevel[bFacei]);
        }
        level.transfer(newLevel);
    }
}


bool Foam::ibmRefineFvMesh::targetLevels
(
    const dictionary& dict,
    const bool solution,
    labelList& refineLevel,
    labelList& keepLevel
) const
{
    const label maxLevel = dict.get<label>("maxLevel");
    const scalar nCutCellLayers =
        dict.getOrDefault<scalar>("nCutCellLayers", 2);
    const label nBufferLayers = dict.getOrDefault<label>("nBufferLayers", 1);

    const labelList& cellLevel = meshCutter_->cellLevel();
    const scalarField r(cellRadius());
    const scalar sqrtD = Foam::sqrt(scalar(nSolutionD()));

    // Distance from the cell centres to the bodies
    scalarField d;
    ibm().wallDistance(cellCentres(), d);
    d = mag(d);

    refineLevel.setSize(nCells());
    keepLevel.setSize(nCells());
    refineLevel = 0;
    keepLevel = 0;

    // The cut cells and the layers around them: within the cell radius of
    // the wall, plus nCutCellLayers finest cell sizes. A cell keeps its
    // level while its parent (twice the radius, its centre one child
    // radius away) would still be refined.
    forAll(r, celli)
    {
        const scalar hFine =
            2*r[celli]/sqrtD/pow(2.0, max(maxLevel - cellLevel[celli], 0));
        const scalar band = nCutCellLayers*hFine;
        if (d[celli] < r[celli] + band)
        {
            refineLevel[celli] = maxLevel;
        }
        if (d[celli] < 3*r[celli] + band)
        {
            keepLevel[celli] = maxLevel;
        }
    }

    // Refinement regions
    labelList fieldRefine(nCells(), Zero);
    labelList fieldKeep(nCells(), Zero);
    bool anyField = false;
    bool complete = true;

    for (const entry& e : dict.subOrEmptyDict("regions"))
    {
        if (!e.isDict()) continue;
        const dictionary& rd = e.dict();
        const word type(rd.get<word>("type"));
        const label level = min(rd.get<label>("level"), maxLevel);

        if (type == "distance")
        {
            const scalar dist = rd.get<scalar>("distance");
            forAll(r, celli)
            {
                if (d[celli] - r[celli] < dist)
                {
                    refineLevel[celli] = max(refineLevel[celli], level);
                }
                if (d[celli] - 3*r[celli] < dist)
                {
                    keepLevel[celli] = max(keepLevel[celli], level);
                }
            }
        }
        else if (type == "box")
        {
            // Cells whose centre lies within their radius of the box (3
            // radii for keeping), in the solved directions only
            const boundBox bb(rd.get<point>("min"), rd.get<point>("max"));
            const Vector<label>& solD = solutionD();
            const vectorField& C = cellCentres();
            forAll(r, celli)
            {
                scalar gap = 0;
                for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
                {
                    if (solD[cmpt] == -1) continue;
                    const scalar x = C[celli][cmpt];
                    gap = max
                    (
                        gap,
                        max(bb.min()[cmpt] - x, x - bb.max()[cmpt])
                    );
                }
                if (gap < r[celli])
                {
                    refineLevel[celli] = max(refineLevel[celli], level);
                }
                if (gap < 3*r[celli])
                {
                    keepLevel[celli] = max(keepLevel[celli], level);
                }
            }
        }
        else if (type == "field")
        {
            if (!solution) continue;

            const word name(rd.get<word>("field"));
            const scalar lower = rd.get<scalar>("lowerBound");
            const scalar upper = rd.get<scalar>("upperBound");
            scalarField value;
            if (!regionField(name, value))
            {
                Info<< "    region " << e.keyword() << ": no field " << name
                    << " (yet)" << endl;
                complete = false;
                continue;
            }
            anyField = true;
            forAll(value, celli)
            {
                if (value[celli] >= lower && value[celli] <= upper)
                {
                    fieldRefine[celli] = max(fieldRefine[celli], level);
                }
            }
        }
        else
        {
            FatalIOErrorInFunction(rd)
                << "Unknown region type " << type << " of region "
                << e.keyword() << ", expected distance, box or field"
                << exit(FatalIOError);
        }
    }

    // Solution-based regions with a buffer, and a wider one for keeping
    if (returnReduce(anyField, orOp<bool>()))
    {
        fieldKeep = fieldRefine;
        dilate(fieldRefine, nBufferLayers);
        dilate(fieldKeep, nBufferLayers + 1);
        forAll(refineLevel, celli)
        {
            refineLevel[celli] = max(refineLevel[celli], fieldRefine[celli]);
            keepLevel[celli] = max(keepLevel[celli], fieldKeep[celli]);
        }
    }

    forAll(keepLevel, celli)
    {
        keepLevel[celli] = max(keepLevel[celli], refineLevel[celli]);
    }

    return returnReduce(complete, andOp<bool>());
}


Foam::autoPtr<Foam::mapPolyMesh> Foam::ibmRefineFvMesh::changeTopology
(
    polyTopoChange& meshMod,
    const List<Pair<word>>& fluxes
)
{
    const vectorField SfOld(faceAreas());

    // The cut-cell geometry belongs to the old mesh until it is rebuilt
    ibm().outOfDate();

    autoPtr<mapPolyMesh> map = meshMod.changeMesh(*this, false);
    updateMesh(map());

    // Faces that are new or whose area vector has changed (split, merged),
    // since the start of the adaptation. A face that has only been reversed
    // (its owner and neighbour swapped) keeps its flux with the other sign:
    // rebuilt from the velocity as a changed face it would lose its
    // divergence-free value, and only in the decompositions where it is not
    // on a processor patch, whose faces are never reversed. The refinement
    // engine and removeFaces reverse faces without a flux flip, for which
    // the mapping does not change the sign
    const labelList& faceMap = map().faceMap();
    const vectorField& Sf = faceAreas();
    bitSet changed(nFaces());
    bitSet reversed(nInternalFaces());
    forAll(faceMap, facei)
    {
        const label oldFacei = faceMap[facei];
        if
        (
            facei < nInternalFaces()
         && oldFacei >= 0
         && mag(Sf[facei] + SfOld[oldFacei]) <= 1e-9*mag(Sf[facei])
        )
        {
            reversed.set(facei);
            if (changedFaces_.test(oldFacei)) changed.set(facei);
            continue;
        }
        if
        (
            oldFacei < 0
         || changedFaces_.test(oldFacei)
         || mag(Sf[facei] - SfOld[oldFacei]) > 1e-9*mag(Sf[facei])
        )
        {
            changed.set(facei);
        }
    }
    changedFaces_.transfer(changed);

    const labelHashSet& flipped = map().flipFaceFlux();
    for (const Pair<word>& names : fluxes)
    {
        surfaceScalarField* phi =
            getObjectPtr<surfaceScalarField>(names.first());
        while (phi)
        {
            const bool mapped = phi->is_oriented();
            for (label facei = 0; facei < nInternalFaces(); ++facei)
            {
                if (reversed.test(facei) != (mapped && flipped.found(facei)))
                {
                    (*phi)[facei] *= -1;
                }
            }
            phi = phi->nOldTimes() ? &phi->oldTime() : nullptr;
        }
    }

    if (debug)
    {
        checkMesh(true);
        meshCutter_->checkRefinementLevels(-1, labelList());
        checkProcessorPatches();
    }

    return map;
}


Foam::wordList Foam::ibmRefineFvMesh::prolongNames(const dictionary& dict)
{
    return dict.getOrDefault<wordList>("prolongate", wordList({"U"}));
}


template<class Type>
void Foam::ibmRefineFvMesh::storeGradients
(
    const wordList& names,
    HashTable<PtrList<Field<typename outerProduct<vector, Type>::type>>>& grads
) const
{
    typedef GeometricField<Type, fvPatchField, volMesh> FieldType;
    typedef typename outerProduct<vector, Type>::type GradType;

    IStringStream schemeData("cellLimited Gauss linear 1");
    const tmp<fv::gradScheme<Type>> scheme
    (
        fv::gradScheme<Type>::New(*this, schemeData)
    );

    for (const word& name : names)
    {
        const FieldType* fld = cfindObject<FieldType>(name);
        if (!fld) continue;

        PtrList<Field<GradType>>& g = grads(name);
        while (true)
        {
            g.append
            (
                new Field<GradType>
                (
                    scheme().calcGrad(*fld, "grad(" + fld->name() + ')')()
                   .primitiveField()
                )
            );
            if (!fld->nOldTimes()) break;
            fld = &fld->oldTime();
        }
    }
}


template<class Type>
void Foam::ibmRefineFvMesh::prolong
(
    const HashTable
    <
        PtrList<Field<typename outerProduct<vector, Type>::type>>
    >& grads,
    const labelList& cellMap,
    const bitSet& linear,
    const vectorField& Cold
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> FieldType;

    const vectorField& C = cellCentres();
    forAllConstIters(grads, iter)
    {
        FieldType* fld = getObjectPtr<FieldType>(iter.key());
        const auto& g = iter.val();
        forAll(g, k)
        {
            Field<Type>& f = fld->primitiveFieldRef();
            forAll(cellMap, celli)
            {
                const label oldCelli = cellMap[celli];
                if (oldCelli >= 0 && linear.test(oldCelli))
                {
                    f[celli] += (C[celli] - Cold[oldCelli]) & g[k][oldCelli];
                }
            }
            if (k + 1 < g.size()) fld = &fld->oldTime();
        }
    }
}


void Foam::ibmRefineFvMesh::refine
(
    const labelList& cells,
    const dictionary& dict
)
{
    // Linear prolongation from the cells to refine that are fluid and whose
    // face neighbours are fluid (the gradient of a wall cell mixes in the
    // solid values); the cut-cell fraction is that of the old mesh (mapped
    // by value at earlier passes: a child of a cut cell stays marked cut)
    const wordList prolongate(prolongNames(dict));
    bitSet linear(nCells());
    const scalarField& alpha = ibm().alpha();
    if (prolongate.size() && alpha.size() == nCells())
    {
        const scalar fluid = 1 - 1e-9;
        boolList wet(nCells());
        forAll(wet, celli) wet[celli] = alpha[celli] > fluid;

        boolList wetNbr(nBoundaryFaces(), true);
        for (const polyPatch& pp : boundaryMesh())
        {
            if (pp.coupled())
            {
                forAll(pp, i)
                {
                    wetNbr[pp.start() + i - nInternalFaces()] =
                        wet[pp.faceCells()[i]];
                }
            }
        }
        syncTools::swapBoundaryFaceList(*this, wetNbr);

        boolList wetAround(wet);
        for (label facei = 0; facei < nInternalFaces(); ++facei)
        {
            const label own = faceOwner()[facei];
            const label nei = faceNeighbour()[facei];
            const bool both = wet[own] && wet[nei];
            wetAround[own] = wetAround[own] && both;
            wetAround[nei] = wetAround[nei] && both;
        }
        for (label facei = nInternalFaces(); facei < nFaces(); ++facei)
        {
            const label own = faceOwner()[facei];
            wetAround[own] = wetAround[own] && wetNbr[facei - nInternalFaces()];
        }

        for (const label celli : cells)
        {
            if (wetAround[celli]) linear.set(celli);
        }
    }

    HashTable<PtrList<vectorField>> gradScalar;
    HashTable<PtrList<tensorField>> gradVector;
    const bool any = returnReduce(linear.any(), orOp<bool>());
    if (any)
    {
        storeGradients<scalar>(prolongate, gradScalar);
        storeGradients<vector>(prolongate, gradVector);
    }
    const vectorField Cold(cellCentres());

    polyTopoChange meshMod(*this);
    meshCutter_->setRefinement(cells, meshMod);
    autoPtr<mapPolyMesh> map = changeTopology(meshMod, fluxNames(dict));

    if (any)
    {
        prolong<scalar>(gradScalar, map().cellMap(), linear, Cold);
        prolong<vector>(gradVector, map().cellMap(), linear, Cold);
    }
    correctCoupledPatches();

    Info<< "    refined from " << returnReduce(map().nOldCells(), sumOp<label>())
        << " to " << globalData().nTotalCells() << " cells" << endl;
}


void Foam::ibmRefineFvMesh::unrefine
(
    const labelList& splitElems,
    const dictionary& dict
)
{
    polyTopoChange meshMod(*this);
    meshCutter_->setUnrefinement(splitElems, meshMod);
    autoPtr<mapPolyMesh> map = changeTopology(meshMod, fluxNames(dict));
    correctCoupledPatches();

    Info<< "    unrefined from "
        << returnReduce(map().nOldCells(), sumOp<label>())
        << " to " << globalData().nTotalCells() << " cells" << endl;
}


Foam::List<Foam::Pair<Foam::word>> Foam::ibmRefineFvMesh::fluxNames
(
    const dictionary& dict
)
{
    return dict.getOrDefault<List<Pair<word>>>
    (
        "correctFluxes",
        List<Pair<word>>(1, Pair<word>("phi", "U"))
    );
}


Foam::tmp<Foam::scalarField> Foam::ibmRefineFvMesh::coupledFluxMismatch
(
    const surfaceScalarField& phi
) const
{
    scalarField phiB(nBoundaryFaces(), Zero);
    forAll(phi.boundaryField(), patchi)
    {
        const polyPatch& pp = boundaryMesh()[patchi];
        if (pp.coupled())
        {
            SubList<scalar>(phiB, pp.size(), pp.start() - nInternalFaces()) =
                phi.boundaryField()[patchi];
        }
    }
    scalarField phiNbr(phiB);
    syncTools::swapBoundaryFaceList(*this, phiNbr);
    return mag(phiB + phiNbr)/(mag(phiB) + mag(phiNbr) + VSMALL);
}


void Foam::ibmRefineFvMesh::correctFluxes(const dictionary& dict)
{
    // The mapped flux is kept where the faces have not changed; on the new,
    // split and merged faces it is the cut-cell flux of the mapped velocity,
    // at every stored time level of the flux. A flux level deeper than the
    // velocity's takes the oldest stored velocity: at the first step the
    // solver keeps the flux two steps back (backward ddtCorr) while the
    // velocity has only its old level, which the start-up state equals
    const List<Pair<word>> fluxes(fluxNames(dict));

    for (const Pair<word>& names : fluxes)
    {
        surfaceScalarField* phiPtr = getObjectPtr<surfaceScalarField>(names.first());
        const volVectorField* UPtr = cfindObject<volVectorField>(names.second());
        if (!phiPtr || !UPtr) continue;

        surfaceScalarField* phi = phiPtr;
        const volVectorField* U = UPtr;
        while (true)
        {
            const tmp<surfaceScalarField> tphiU(ibm().flux(*U));
            const surfaceScalarField& phiU = tphiU();

            for (label facei = 0; facei < nInternalFaces(); ++facei)
            {
                if (changedFaces_.test(facei)) (*phi)[facei] = phiU[facei];
            }
            forAll(phi->boundaryField(), patchi)
            {
                fvsPatchScalarField& pp = phi->boundaryFieldRef()[patchi];
                const label start = boundaryMesh()[patchi].start();
                forAll(pp, i)
                {
                    if (changedFaces_.test(start + i))
                    {
                        pp[i] = phiU.boundaryField()[patchi][i];
                    }
                }
            }

            if (!phi->nOldTimes()) break;
            phi = &phi->oldTime();
            if (U->nOldTimes()) U = &U->oldTime();
        }
    }
}


void Foam::ibmRefineFvMesh::updateWallDistance()
{
    // wallDist recomputes on a topology change already in fvMesh::updateMesh,
    // before the cut-cell geometry is rebuilt (ibmLevelSet then keeps the
    // mapped distance), and clears its request; movePoints() would not
    // recompute. updateMesh() with an identity map requests it again
    HashTable<wallDist*> wallDists(lookupClass<wallDist>());
    forAllIters(wallDists, iter)
    {
        iter.val()->updateMesh(mapPolyMesh(*this));
    }
}


Foam::scalar Foam::ibmRefineFvMesh::imbalance(const labelList& nCellsProc)
{
    const scalar mean = scalar(sum(nCellsProc))/nCellsProc.size();
    return max(nCellsProc)/max(mean, SMALL) - 1;
}


Foam::labelList Foam::ibmRefineFvMesh::nCellsProc() const
{
    labelField n(Pstream::nProcs(), Zero);
    n[Pstream::myProcNo()] = nCells();
    reduce(n, sumOp<labelField>());
    return labelList(n);
}


template<class Type>
void Foam::ibmRefineFvMesh::correctCoupledPatches()
{
    typedef GeometricField<Type, fvPatchField, volMesh> GeoField;

    // In the same order on every processor (sorted names, old time levels
    // included), each field with one exchange
    for (const word& name : sortedNames<GeoField>())
    {
        typename GeoField::Boundary& bf =
            lookupObjectRef<GeoField>(name).boundaryFieldRef();

        const label nReq = Pstream::nRequests();
        forAll(bf, patchi)
        {
            if (bf[patchi].coupled())
            {
                bf[patchi].initEvaluate(Pstream::commsTypes::nonBlocking);
            }
        }
        Pstream::waitRequests(nReq);
        forAll(bf, patchi)
        {
            if (bf[patchi].coupled())
            {
                bf[patchi].evaluate(Pstream::commsTypes::nonBlocking);
            }
        }
    }
}


void Foam::ibmRefineFvMesh::correctCoupledPatches()
{
    correctCoupledPatches<scalar>();
    correctCoupledPatches<vector>();
    correctCoupledPatches<sphericalTensor>();
    correctCoupledPatches<symmTensor>();
    correctCoupledPatches<tensor>();
}


void Foam::ibmRefineFvMesh::printFieldSums(const dictionary& dict) const
{
    // Per field a sum over the cells that a redistribution does not change:
    // |net flux| for the fluxes of correctFluxes, |value| for the volume
    // fields (old time levels included)
    const List<Pair<word>> fluxes(fluxNames(dict));
    for (const Pair<word>& names : fluxes)
    {
        for (const word& name : sortedNames<surfaceScalarField>())
        {
            if (name != names.first() && !name.starts_with(names.first() + "_0"))
            {
                continue;
            }
            const surfaceScalarField& f = lookupObject<surfaceScalarField>(name);
            scalarField net(nCells(), Zero);
            forAll(faceNeighbour(), facei)
            {
                net[faceOwner()[facei]] += f[facei];
                net[faceNeighbour()[facei]] -= f[facei];
            }
            forAll(f.boundaryField(), patchi)
            {
                const labelUList& fc = boundary()[patchi].faceCells();
                forAll(fc, i)
                {
                    net[fc[i]] += f.boundaryField()[patchi][i];
                }
            }
            Info<< "        " << name << ": sum |net flux| "
                << gSum(mag(net)) << ", coupled faces max |phi + phi_nbr|/"
                << "(|phi| + |phi_nbr|) "
                << gMax(coupledFluxMismatch(f)()) << endl;
        }
    }
    for (const word& name : sortedNames<volScalarField>())
    {
        Info<< "        " << name << ": sum |value| "
            << gSum(mag(lookupObject<volScalarField>(name).primitiveField()))
            << endl;
    }
    for (const word& name : sortedNames<volVectorField>())
    {
        Info<< "        " << name << ": sum |value| "
            << gSum(mag(lookupObject<volVectorField>(name).primitiveField()))
            << endl;
    }
}


bool Foam::ibmRefineFvMesh::balance(const dictionary& dict)
{
    if
    (
        !Pstream::parRun()
     || !dict.getOrDefault<bool>("enableBalancing", false)
    )
    {
        return false;
    }

    const scalar allowedImbalance =
        dict.getOrDefault<scalar>("allowedImbalance", 0.2);

    const labelList nOld(nCellsProc());
    const scalar oldImbalance = imbalance(nOld);
    Info<< "    load balance: imbalance " << oldImbalance
        << " (cells per processor " << min(nOld) << " to " << max(nOld)
        << ")" << endl;
    if (oldImbalance <= allowedImbalance)
    {
        return false;
    }

    // Every cell that descends from one cell of the background mesh goes
    // to the same processor, so that the refinement history is distributed
    // whole (refinementHistoryMultiDim::distribute keeps the history of a
    // family only if all its cells move together). The decomposition works
    // on these clusters, weighted by their number of cells.
    const refinementHistoryMultiDim& history = meshCutter_->history();
    labelList cellToCluster(nCells(), -1);
    label nClusters = 0;
    if (history.active())
    {
        const labelList& visible = history.visibleCells();
        const auto& splitCells = history.splitCells();
        labelList topToCluster(splitCells.size(), -1);
        forAll(visible, celli)
        {
            label index = visible[celli];
            if (index < 0) continue;
            while (splitCells[index].parent_ >= 0)
            {
                index = splitCells[index].parent_;
            }
            if (topToCluster[index] < 0)
            {
                topToCluster[index] = nClusters++;
            }
            cellToCluster[celli] = topToCluster[index];
        }
    }
    forAll(cellToCluster, celli)
    {
        if (cellToCluster[celli] < 0)
        {
            cellToCluster[celli] = nClusters++;
        }
    }

    pointField clusterCentres(nClusters, Zero);
    scalarField clusterWeights(nClusters, Zero);
    forAll(cellToCluster, celli)
    {
        clusterCentres[cellToCluster[celli]] += cellCentres()[celli];
        clusterWeights[cellToCluster[celli]] += 1;
    }
    clusterCentres /= clusterWeights;

    // The method of the balancing (default scotch), its coefficients from
    // system/decomposeParDict if it has them
    dictionary decompDict;
    {
        IOobject io
        (
            "decomposeParDict",
            time().system(),
            *this,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        );
        if (io.typeHeaderOk<IOdictionary>(true))
        {
            decompDict = IOdictionary(io);
        }
    }
    decompDict.remove("constraints");
    decompDict.set("numberOfSubdomains", Pstream::nProcs());
    decompDict.set
    (
        "method",
        dict.getOrDefault<word>("balanceMethod", "scotch")
    );

    const labelList distribution
    (
        decompositionMethod::New(decompDict)->decompose
        (
            *this,
            cellToCluster,
            clusterCentres,
            clusterWeights
        )
    );

    labelField nNew(Pstream::nProcs(), Zero);
    for (const label proci : distribution)
    {
        ++nNew[proci];
    }
    reduce(nNew, sumOp<labelField>());
    const scalar newImbalance = imbalance(nNew);

    if
    (
        newImbalance > allowedImbalance
     && newImbalance > 0.5*oldImbalance
    )
    {
        Info<< "    load balance: kept, the best decomposition found has "
            << "imbalance " << newImbalance << endl;
        return false;
    }

    // fvMeshDistribute needs a patch that is neither empty nor coupled to
    // hold the exposed faces for a while. A domain periodic in every solved
    // direction gets one without faces.
    {
        bool found = false;
        for (const polyPatch& pp : boundaryMesh())
        {
            if
            (
                !isA<emptyPolyPatch>(pp)
             && !pp.coupled()
             && !isA<mappedPatchBase>(pp)
            )
            {
                found = true;
            }
        }
        if (!found)
        {
            Info<< "    load balance: adding the patch loadBalancing "
                << "without faces (no patch is neither empty nor coupled)"
                << endl;

            // zeroGradient on the volume fields (they may be solved for),
            // calculated on the surface fields
            dictionary patchFieldDict;
            dictionary zeroGradient;
            zeroGradient.add("type", "zeroGradient");
            wordList names(this->names<volScalarField>());
            names.append(this->names<volVectorField>());
            names.append(this->names<volSphericalTensorField>());
            names.append(this->names<volSymmTensorField>());
            names.append(this->names<volTensorField>());
            for (const word& name : names)
            {
                patchFieldDict.add(name, zeroGradient);
            }

            fvMeshTools::addPatch
            (
                *this,
                polyPatch
                (
                    "loadBalancing",
                    0,
                    nInternalFaces(),
                    0,
                    boundaryMesh(),
                    polyPatch::typeName
                ),
                patchFieldDict,
                "calculated",
                true
            );
            (void)solutionD();
            (void)geometricD();
        }
    }

    if (debug)
    {
        Info<< "    fields before the redistribution:" << endl;
        printFieldSums(dict);
    }

    // The faces the adaptation has changed (their flux is rebuilt after the
    // redistribution; none is created or changed by it)
    labelList changed(nFaces(), Zero);
    for (const label facei : changedFaces_)
    {
        changed[facei] = 1;
    }

    // The cut-cell geometry belongs to the old mesh until it is rebuilt.
    // The mesh changes in several steps; the refinement levels and history
    // follow at the end.
    ibm().outOfDate();
    distributing_ = true;
    autoPtr<mapDistributePolyMesh> map =
        fvMeshDistribute(*this).distribute(distribution);
    distributing_ = false;

    (void)solutionD();
    (void)geometricD();
    meshCutter_->distribute(map());

    correctCoupledPatches();

    if (debug)
    {
        Info<< "    fields after the redistribution:" << endl;
        printFieldSums(dict);
    }

    map().distributeFaceData(changed);

    // fvMeshDistribute (v2106 to v2506) can give the two sides of a face
    // that has become a processorCyclic face different fluxes: such faces
    // are rebuilt with the changed ones (at every stored time level)
    label nInconsistent = 0;
    for (const Pair<word>& names : fluxNames(dict))
    {
        const surfaceScalarField* phiPtr =
            cfindObject<surfaceScalarField>(names.first());
        while (phiPtr)
        {
            const scalarField mismatch(coupledFluxMismatch(*phiPtr));
            forAll(mismatch, bFacei)
            {
                const label facei = bFacei + nInternalFaces();
                if (mismatch[bFacei] > 1e-8 && changed[facei] == 0)
                {
                    changed[facei] = 1;
                    ++nInconsistent;
                }
            }
            phiPtr = phiPtr->nOldTimes() ? &phiPtr->oldTime() : nullptr;
        }
    }
    reduce(nInconsistent, sumOp<label>());
    if (nInconsistent)
    {
        Info<< "    load balance: " << nInconsistent << " coupled faces with "
            << "different fluxes on their two sides, rebuilt" << endl;
    }
    changedFaces_.reset();
    changedFaces_.resize(nFaces());
    forAll(changed, facei)
    {
        if (changed[facei] != 0) changedFaces_.set(facei);
    }

    const labelList nNow(nCellsProc());
    Info<< "    load balance: redistributed, imbalance " << imbalance(nNow)
        << " (cells per processor " << min(nNow) << " to " << max(nNow)
        << ")" << endl;

    return true;
}


void Foam::ibmRefineFvMesh::checkProcessorPatches() const
{
    if (!Pstream::parRun()) return;

    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
    for (const polyPatch& pp : boundaryMesh())
    {
        if (isA<processorPolyPatch>(pp))
        {
            const auto& ppp = refCast<const processorPolyPatch>(pp);
            UOPstream to(ppp.neighbProcNo(), pBufs);
            to << ppp.size() << ppp.nPoints() << ppp.nEdges();
        }
    }
    pBufs.finishedSends();
    for (const polyPatch& pp : boundaryMesh())
    {
        if (isA<processorPolyPatch>(pp))
        {
            const auto& ppp = refCast<const processorPolyPatch>(pp);
            UIPstream from(ppp.neighbProcNo(), pBufs);
            label nf, np, ne;
            from >> nf >> np >> ne;
            if (nf != ppp.size() || np != ppp.nPoints() || ne != ppp.nEdges())
            {
                Pout<< "    patch " << pp.name() << ": faces/points/edges "
                    << ppp.size() << ' ' << ppp.nPoints() << ' '
                    << ppp.nEdges() << ", neighbour " << nf << ' ' << np
                    << ' ' << ne << endl;
            }
        }
    }
}


void Foam::ibmRefineFvMesh::checkCutCells(const label maxLevel) const
{
    const labelList& cellLevel = meshCutter_->cellLevel();
    const bitSet& cut = ibm().cutCells();

    // Cut cells below maxLevel, and cut cells with a face neighbour below
    // maxLevel
    labelList neiLevel;
    syncTools::swapBoundaryCellList(*this, cellLevel, neiLevel);

    label nCoarseCut = 0;
    label nCoarseNeighbour = 0;
    for (const label celli : cut)
    {
        if (cellLevel[celli] < maxLevel) ++nCoarseCut;

        for (const label facei : cells()[celli])
        {
            label other = -1;
            if (facei < nInternalFaces())
            {
                other = cellLevel[faceOwner()[facei] == celli
                    ? faceNeighbour()[facei] : faceOwner()[facei]];
            }
            else if (boundaryMesh()[boundaryMesh().whichPatch(facei)].coupled())
            {
                other = neiLevel[facei - nInternalFaces()];
            }
            if (other >= 0 && other < maxLevel)
            {
                ++nCoarseNeighbour;
                break;
            }
        }
    }
    reduce(nCoarseCut, sumOp<label>());
    reduce(nCoarseNeighbour, sumOp<label>());

    if (nCoarseCut || nCoarseNeighbour)
    {
        WarningInFunction
            << nCoarseCut << " cut cells below maxLevel " << maxLevel << ", "
            << nCoarseNeighbour << " with a face neighbour below it: a body "
            << "has moved out of its refined band (increase nCutCellLayers "
            << "or decrease refineInterval)" << endl;
    }
    else
    {
        Info<< "    all cut cells and their face neighbours at level "
            << maxLevel << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ibmRefineFvMesh::ibmRefineFvMesh(const IOobject& io, const bool doInit)
:
    dynamicFvMesh(io, doInit),
    meshCutter_(nullptr),
    nAdapt_(0),
    changedFaces_(),
    distributing_(false)
{
    if (doInit)
    {
        init(false);    // the base is initialised already
    }
}


bool Foam::ibmRefineFvMesh::init(const bool doInit)
{
    if (doInit)
    {
        dynamicFvMesh::init(doInit);
    }

    meshCutter_ = hexRef::New(*this);

    // The engine splits hexahedra: a cell of the background mesh must have
    // six faces of four points each, and a cell refined before (restart)
    // must still have its eight anchor points
    const labelList& cellLevel = meshCutter_->cellLevel();
    const labelList& pointLevel = meshCutter_->pointLevel();

    labelList nAnchors(nCells(), Zero);
    forAll(pointCells(), pointi)
    {
        for (const label celli : pointCells()[pointi])
        {
            if (pointLevel[pointi] <= cellLevel[celli]) ++nAnchors[celli];
        }
    }

    label nBad = 0;
    forAll(nAnchors, celli)
    {
        const cell& cFaces = cells()[celli];
        bool bad = (nAnchors[celli] != 8 || cFaces.size() < 6);
        for (const label facei : cFaces)
        {
            if (faces()[facei].size() < 4) bad = true;
        }
        if (bad) ++nBad;
    }
    reduce(nBad, sumOp<label>());
    if (nBad)
    {
        FatalErrorInFunction
            << nBad << " cells are not (split) hexahedra: " << typeName
            << " needs a hexahedral background mesh (blockMesh)"
            << exit(FatalError);
    }

    const dictionary dict(coeffs());
    Info<< typeName << ": " << nSolutionD() << "-D, maxLevel "
        << dict.get<label>("maxLevel") << ", "
        << dict.getOrDefault<scalar>("nCutCellLayers", 2)
        << " finest cell layers around the walls, level up to "
        << gMax(cellLevel) << " now" << endl;

    return true;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::ibmRefineFvMesh::update()
{
    const dictionary dict(coeffs());

    const label refineInterval = dict.get<label>("refineInterval");
    const label maxLevel = dict.get<label>("maxLevel");
    const label maxCells = dict.getOrDefault<label>("maxCells", labelMax);
    const bool unrefineCells = dict.getOrDefault<bool>("unrefine", true);

    if (maxLevel < 0 || refineInterval < 0)
    {
        FatalIOErrorInFunction(dict)
            << "maxLevel and refineInterval must not be negative"
            << exit(FatalIOError);
    }

    // The first update of a run on the background mesh builds the mesh;
    // then every refineInterval steps of the time index, so that a run
    // restarted on its adapted mesh adapts at the steps of the continuous run
    const bool build =
        nAdapt_ == 0 && gMax(meshCutter_->cellLevel()) == 0;
    const bool due =
        build
     || (refineInterval > 0 && time().timeIndex() % refineInterval == 0);

    topoChanging(false);
    if (!due)
    {
        return false;
    }

    Info<< typeName << ": adapting the mesh" << endl;
    bool changed = false;
    changedFaces_.reset();
    changedFaces_.resize(nFaces());

    // Refine until every cell has reached its target (one level per pass)
    for (label pass = 0; pass <= maxLevel; ++pass)
    {
        const bool solution = globalData().nTotalCells() < maxCells;

        labelList refineLevel, keepLevel;
        targetLevels(dict, solution, refineLevel, keepLevel);

        const labelList& cellLevel = meshCutter_->cellLevel();
        DynamicList<label> candidates(nCells()/8);
        forAll(cellLevel, celli)
        {
            if (cellLevel[celli] < refineLevel[celli])
            {
                candidates.append(celli);
            }
        }

        // 2:1 balance: adds the cells the candidates need
        const labelList cellsToRefine
        (
            meshCutter_->consistentRefinement(candidates, true)
        );
        if (returnReduce(cellsToRefine.size(), sumOp<label>()) == 0)
        {
            break;
        }

        refine(cellsToRefine, dict);
        changed = true;
    }

    // Coarsen the cells above the level they keep (one level per update),
    // not while the field of a region is missing (e.g. a function object
    // that has not run yet after a restart)
    labelList refineLevel, keepLevel;
    if
    (
        unrefineCells
     && targetLevels(dict, true, refineLevel, keepLevel)
    )
    {
        const labelList& cellLevel = meshCutter_->cellLevel();
        bitSet keep(nCells());
        forAll(cellLevel, celli)
        {
            if (cellLevel[celli] <= keepLevel[celli]) keep.set(celli);
        }

        const labelList splitElems
        (
            meshCutter_->selectUnrefineElems(keep, bitSet(nPoints(), true))
        );
        if (returnReduce(splitElems.size(), sumOp<label>()))
        {
            unrefine(splitElems, dict);
            changed = true;
        }
    }

    if (++nAdapt_ % 10 == 0)
    {
        // Unrefinement leaves holes in the history
        const_cast<refinementHistoryMultiDim&>
        (
            meshCutter_->history()
        ).compact();
    }

    if (changed)
    {
        // Load balancing, before the rebuild (one rebuild on the final
        // distribution); the changed faces go with the mesh
        balance(dict);

        // The cut-cell geometry, the fluxes on the changed faces, then the
        // wall distance that depends on the geometry
        ibm().updateMesh();
        correctFluxes(dict);
        ibm().resetOldFractions(changedFaces_);
        updateWallDistance();
        checkCutCells(maxLevel);
    }

    topoChanging(changed);
    if (changed)
    {
        moving(false);
    }

    return changed;
}


void Foam::ibmRefineFvMesh::updateMesh(const mapPolyMesh& mpm)
{
    // Maps every registered field. The wall distance waits for the cut-cell
    // geometry (patchDistMethods::ibmLevelSet::movePoints).
    dynamicFvMesh::updateMesh(mpm);
    if (distributing_)
    {
        return;
    }
    meshCutter_->updateMesh(mpm);

    // The solved and geometric directions are recomputed on demand with a
    // global reduction: do it here on every processor, before code that
    // runs on some processors only (the cut cells) asks for them
    (void)solutionD();
    (void)geometricD();
}


bool Foam::ibmRefineFvMesh::writeObject
(
    IOstreamOption streamOpt,
    const bool valid
) const
{
    // Refinement data with the mesh in the current time directory
    const_cast<hexRef&>(meshCutter_()).setInstance(time().timeName());

    volScalarField level
    (
        IOobject
        (
            "refinementLevel",
            time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        *this,
        dimensionedScalar(dimless, Zero),
        "zeroGradient"
    );
    forAll(level, celli)
    {
        level[celli] = meshCutter_->cellLevel()[celli];
    }

    return
        dynamicFvMesh::writeObject(streamOpt, valid)
     && meshCutter_->write(valid)
     && level.write();
}


// ************************************************************************* //
