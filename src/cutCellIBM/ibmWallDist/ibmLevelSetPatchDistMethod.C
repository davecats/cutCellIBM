#include "ibmLevelSetPatchDistMethod.H"
#include "meshWavePatchDistMethod.H"
#include "cutCellGeometry.H"
#include "fvMesh.H"
#include "fvc.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace patchDistMethods
{
    defineTypeNameAndDebug(ibmLevelSet, 0);
    addToRunTimeSelectionTable(patchDistMethod, ibmLevelSet, dictionary);
}
}


Foam::patchDistMethods::ibmLevelSet::ibmLevelSet
(
    const dictionary& dict,
    const fvMesh& mesh,
    const labelHashSet& patchIDs
)
:
    patchDistMethod(mesh, patchIDs)
{}


bool Foam::patchDistMethods::ibmLevelSet::movePoints()
{
    const cutCellGeometry* ibmPtr =
        mesh_.cfindObject<cutCellGeometry>("ibmProperties");
    return !ibmPtr || ibmPtr->upToDate();
}


bool Foam::patchDistMethods::ibmLevelSet::correct(volScalarField& y)
{
    const cutCellGeometry* ibmPtr =
        mesh_.cfindObject<cutCellGeometry>("ibmProperties");
    if (!ibmPtr)
    {
        FatalErrorInFunction
            << "wallDist method ibmLevelSet needs the cut-cell geometry "
            << "(constant/ibmProperties), constructed before the turbulence "
            << "model" << exit(FatalError);
    }
    const cutCellGeometry& ibm = *ibmPtr;

    // Only the no-slip bodies are walls: a free-slip immersed wall is no
    // wall to the turbulence models, as a slip or symmetry patch is none to
    // meshWave (V16: free-slip bodies ahead of and behind the bump). Cells
    // of a merged group (small cut cells linked to a master) are one control
    // volume: every cell of the group gets the distance of its centroid
    scalarField d;
    ibm.noSlipWallDistance(d);

    // A topology change (adaptive refinement) asks before the geometry has
    // been rebuilt on the new mesh: keep the mapped distance, the mesh asks
    // again after the rebuild (ibmRefineFvMesh::updateWallDistance). All
    // processors together: below they exchange the coupled values
    if (returnReduce(d.size() != mesh_.nCells(), orOp<bool>()))
    {
        return false;
    }

    // wallDist does not register y (nor n), so a topology change does not
    // map it: bring it to the current mesh (n follows from grad(y))
    if (y.size() != mesh_.nCells())
    {
        y = volScalarField
        (
            IOobject
            (
                y.name(),
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh_,
            dimensionedScalar(y.dimensions(), GREAT),
            y.boundaryField().types()
        );
    }

    // Distance to the wall patches of the mesh, if there are any
    if (patchIDs_.size())
    {
        meshWave(mesh_, patchIDs_).correct(y);
    }
    else
    {
        y = dimensionedScalar(dimLength, GREAT);
    }

    // Distance to the immersed walls at the fluid centroids: the centre of
    // a cut cell may lie in the solid, its fluid centroid never does (for a
    // planar wall its distance is the wall distance alpha V/(2 Awall) of the
    // first-order treatment). Floored in the solid (blanked cells, where the
    // turbulence models must not divide by zero).
    const scalar floor = 1e-9*mag(mesh_.bounds().span());

    scalarField& yI = y.primitiveFieldRef();
    forAll(yI, celli)
    {
        yI[celli] = min(yI[celli], max(d[celli], floor));
    }

    volScalarField::Boundary& bf = y.boundaryFieldRef();
    forAll(bf, patchi)
    {
        if (patchIDs_.found(patchi) || bf[patchi].coupled()) continue;
        fvPatchScalarField& yp = bf[patchi];
        if (yp.empty()) continue;
        scalarField dp;
        ibm.noSlipWallDistance(mesh_.boundary()[patchi].Cf(), dp);
        forAll(yp, i)
        {
            yp[i] = min(yp[i], max(dp[i], floor));
        }
    }

    // Coupled patches hold the values of the neighbour cells, not the
    // distance of the face centres: grad(y) takes them as such (the wall
    // normal of the IDDES filter width and of the ZDES2020 shielding)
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

    return true;
}


bool Foam::patchDistMethods::ibmLevelSet::correct
(
    volScalarField& y,
    volVectorField& n
)
{
    if (!correct(y))
    {
        return false;
    }
    n = fvc::grad(y);
    n /= mag(n) + dimensionedScalar(dimless, SMALL);
    n.correctBoundaryConditions();
    return true;
}
