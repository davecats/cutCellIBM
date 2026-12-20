// After a topology change (adaptive refinement, static bodies): the flux of
// every stored time level is the cut-cell flux of the mapped velocity on the
// changed faces, which is not divergence free on the new mesh. ddtCorr
// carries the old levels into the pressure equation, where their divergence
// acts as a pressure impulse of order 1/deltaT: the forces jumped at every
// adaptation (gate G12 b, finding 53). Each level is projected back onto
// div(phi) = 0 with the operator of the pressure equation (unit mobility, the
// linked groups merged); the pressure itself is not changed.
{
    wordList pcorrTypes
    (
        p.boundaryField().size(),
        zeroGradientFvPatchScalarField::typeName
    );
    forAll(p.boundaryField(), patchi)
    {
        if (p.boundaryField()[patchi].fixesValue())
        {
            pcorrTypes[patchi] = fixedValueFvPatchScalarField::typeName;
        }
    }

    volScalarField pcorr
    (
        IOobject
        (
            "pcorr",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar(sqr(dimLength)/dimTime, Zero),
        pcorrTypes
    );
    mesh.setFluxRequired(pcorr.name());

    const surfaceScalarField mobility
    (
        ibm.thetaInterpolate
        (
            volScalarField
            (
                IOobject
                (
                    "unity",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        )
    );

    for (surfaceScalarField* phik = &phi; phik; )
    {
        pcorr = dimensionedScalar(pcorr.dimensions(), Zero);

        fvScalarMatrix pcorrEqn
        (
            fvm::laplacian(mobility, pcorr) == fvc::div(*phik)
        );
        ibm.constrainPressure(pcorrEqn);
        ibm.linkCells(pcorrEqn);
        pcorrEqn.setReference(pRefCell, 0);
        pcorrEqn.solve(mesh.solver(p.select(true)));

        *phik -= pcorrEqn.flux();
        ibm.syncCoupledFlux(*phik);

        phik = phik->nOldTimes() ? &phik->oldTime() : nullptr;
    }
}
