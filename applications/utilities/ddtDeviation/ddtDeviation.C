// ddtDeviation: per time, the Rhie-Chow deviation d = phi - flux(U) per unit area:
// max, its face centre, rms, and the value at the face nearest to -point (optional)
#include "fvCFD.H"
int main(int argc, char *argv[])
{
    timeSelector::addOptions();
    argList::addOption("point", "vector", "report d at the internal face nearest to this point");
    #include "setRootCase.H"
    #include "createTime.H"
    instantList timeDirs = timeSelector::select0(runTime, args);
    #include "createMesh.H"
    vector pt(Zero); const bool havePt = args.readIfPresent("point", pt);
    forAll(timeDirs, timei)
    {
        runTime.setTime(timeDirs[timei], timei);
        volVectorField U(IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ), mesh);
        surfaceScalarField phi(IOobject("phi", runTime.timeName(), mesh, IOobject::MUST_READ), mesh);
        const surfaceScalarField dv((phi - fvc::flux(U))/mesh.magSf());
        const scalarField& di = dv.primitiveField();
        scalar m = -1; label fm = -1;
        forAll(di, f) { if (mag(di[f]) > m) { m = mag(di[f]); fm = f; } }
        const scalar gm = returnReduce(m, maxOp<scalar>());
        vector pos(Zero); if (fm >= 0 && m == gm) pos = mesh.Cf()[fm];
        reduce(pos, sumOp<vector>());
        const scalar rms = Foam::sqrt(gSum(sqr(di)*mesh.magSf().primitiveField())/gSum(mesh.magSf().primitiveField()));
        scalar dp = 0;
        if (havePt)
        {
            scalar best = GREAT; label fb = -1;
            forAll(di, f) { const scalar r = magSqr(mesh.Cf()[f] - pt); if (r < best) { best = r; fb = f; } }
            const scalar gb = returnReduce(best, minOp<scalar>());
            dp = (fb >= 0 && best == gb) ? di[fb] : 0; reduce(dp, sumOp<scalar>());
        }
        Info<< "t " << runTime.timeName() << " dmax " << gm << " at " << pos << " rms " << rms << " dpoint " << dp << endl;
    }
    return 0;
}
