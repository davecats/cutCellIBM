// Rhie-Chow deviation d = phi - flux(U) per unit area: max and its location
{
    const surfaceScalarField dev(mag(phi - fvc::flux(U))/mesh.magSf());
    const scalarField& di = dev.primitiveField();
    scalar m = -1; label fm = -1;
    forAll(di, facei) { if (di[facei] > m) { m = di[facei]; fm = facei; } }
    const scalar gm = returnReduce(m, maxOp<scalar>());
    vector pos(Zero);
    if (fm >= 0 && m == gm) pos = mesh.Cf()[fm];
    reduce(pos, sumOp<vector>());   // ties: sum (rare)
    // l2 mean
    const scalar l2 = Foam::sqrt(gSum(sqr(di)*mesh.magSf().primitiveField())/gSum(mesh.magSf().primitiveField()));
    Info<< "deviation max " << gm << " at " << pos << " rms " << l2 << endl;

    if (runTime.writeTime())
    {
        volScalarField devC
        (
            IOobject("devCell", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
            mesh, dimensionedScalar(dimVelocity, Zero)
        );
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        forAll(di, facei)
        {
            devC[own[facei]] = max(devC[own[facei]], di[facei]);
            devC[nei[facei]] = max(devC[nei[facei]], di[facei]);
        }
        devC.write();
    }
}
