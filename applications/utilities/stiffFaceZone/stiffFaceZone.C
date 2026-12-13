/*---------------------------------------------------------------------------*\
Application
    stiffFaceZone

Description
    Write the faceZone stiffFaces of the internal faces whose diffusive
    conductance |Sf|*deltaCoeff is at least -ratio (default 10) times the
    smallest internal-face conductance of both of its cells, i.e. the faces
    across which strongly anisotropic (stretched) cells are strongly coupled.

    A decomposition that cuts such faces leaves the strong couplings to the
    processor interfaces, which the processor-local smoothers and
    preconditioners treat explicitly: the pressure solve then needs several
    times more iterations, or stalls (finding 52, doc/validationSuite.md).
    decomposePar keeps the two cells of every face of the zone on one
    processor with

        constraints { stiff { type preserveFaceZones; zones (stiffFaces); } }

    The criterion uses the mesh only, so it applies to immersed and
    body-fitted meshes alike. The largest group of cells glued together is
    reported against the mean cells per processor (-nProcs) as a load-balance
    check.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Write the faceZone of the strongly coupled faces of stretched cells, "
        "for decomposePar to keep them on one processor"
    );
    argList::noParallel();
    argList::addOption
    (
        "ratio", "scalar",
        "conductance ratio to the weakest face of both cells (default 10)"
    );
    argList::addOption("zone", "word", "zone name (default stiffFaces)");
    argList::addOption
    (
        "nProcs", "label",
        "processors for the load-balance report (default: decomposeParDict)"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar ratio = args.getOrDefault<scalar>("ratio", 10);
    const word zoneName = args.getOrDefault<word>("zone", "stiffFaces");

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField w
    (
        mesh.magSf().primitiveField()*mesh.deltaCoeffs().primitiveField()
    );

    scalarField wMin(mesh.nCells(), GREAT);
    forAll(w, facei)
    {
        wMin[own[facei]] = min(wMin[own[facei]], w[facei]);
        wMin[nei[facei]] = min(wMin[nei[facei]], w[facei]);
    }

    DynamicList<label> addr(mesh.nInternalFaces()/4);
    labelList parent(identity(mesh.nCells()));
    auto root = [&parent](label c)
    {
        while (parent[c] != c)
        {
            parent[c] = parent[parent[c]];
            c = parent[c];
        }
        return c;
    };

    forAll(w, facei)
    {
        const label o = own[facei];
        const label n = nei[facei];
        if (w[facei] >= ratio*max(wMin[o], wMin[n]))
        {
            addr.append(facei);
            const label ro = root(o);
            const label rn = root(n);
            if (ro != rn)
            {
                parent[ro] = rn;
            }
        }
    }

    labelList size(mesh.nCells(), Zero);
    forAll(parent, celli)
    {
        size[root(celli)]++;
    }
    label nGroups = 0, nGlued = 0, largest = 0;
    forAll(size, celli)
    {
        if (size[celli] > 1)
        {
            nGroups++;
            nGlued += size[celli];
            largest = max(largest, size[celli]);
        }
    }

    label nProcs = args.getOrDefault<label>("nProcs", 0);
    if (nProcs <= 0)
    {
        IOdictionary decompDict
        (
            IOobject
            (
                "decomposeParDict", runTime.system(), runTime,
                IOobject::READ_IF_PRESENT, IOobject::NO_WRITE
            )
        );
        nProcs = decompDict.getOrDefault<label>("numberOfSubdomains", 1);
    }
    const scalar perProc = scalar(mesh.nCells())/max(nProcs, 1);

    const boolList flipMap(addr.size(), false);
    faceZoneMesh& zones = mesh.faceZones();
    const label zonei = zones.findZoneID(zoneName);
    if (zonei < 0)
    {
        const label n = zones.size();
        zones.setSize(n + 1);
        zones.set(n, new faceZone(zoneName, addr, flipMap, n, zones));
    }
    else
    {
        zones[zonei].resetAddressing(addr, flipMap);
    }
    zones.instance() = mesh.facesInstance();
    zones.writeOpt(IOobject::AUTO_WRITE);
    zones.write();

    Info<< "faceZone " << zoneName << ": " << addr.size() << " of "
        << mesh.nInternalFaces() << " internal faces with conductance >= "
        << ratio << " x the weakest face of both cells" << nl
        << "glued groups: " << nGroups << " with " << nGlued
        << " cells, largest " << largest << " cells = "
        << largest/perProc << " of the mean per processor (" << nProcs
        << " processors)" << nl
        << "written to " << zones.objectPath() << nl << endl;

    if (largest > 0.5*perProc)
    {
        WarningInFunction
            << "the largest glued group has " << largest/perProc
            << " of the mean cells per processor: the decomposition may be "
            << "unbalanced (raise -ratio)" << endl;
    }

    Info<< "End\n" << endl;
    return 0;
}
