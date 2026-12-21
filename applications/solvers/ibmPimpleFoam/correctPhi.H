// After a topology change (adaptive refinement): the flux of every stored
// time level is the cut-cell flux of the mapped velocity on the changed faces,
// which is not divergence free on the new mesh. ddtCorr carries the old levels
// into the pressure equation, where their divergence acts as a pressure
// impulse of order 1/deltaT: the forces jumped at every adaptation (gate G12
// b, finding 53). Each level is projected back onto div(phi) = 0 in the fluid
// cells at least two layers away from any cut or solid cell, with the operator
// of the pressure equation (unit mobility, the linked groups merged); the
// pressure itself is not changed. Nearer the walls every level keeps its
// divergence: a moving wall puts its mass source of that time level into the
// cut cells (the body moves less than a cell per step), and a refined cut
// cell has no mapped value of it per child.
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

    // 1 in the fluid cells two layers away from the walls, else 0
    scalarField interior(pos(ibm.alpha().primitiveField() - (1 - 1e-9)));
    for (label layer = 0; layer < 2; ++layer)
    {
        scalarField nbr(mesh.nBoundaryFaces(), 1);
        forAll(mesh.boundaryMesh(), patchi)
        {
            const polyPatch& pp = mesh.boundaryMesh()[patchi];
            if (pp.coupled())
            {
                forAll(pp, i)
                {
                    nbr[pp.start() + i - mesh.nInternalFaces()] =
                        interior[pp.faceCells()[i]];
                }
            }
        }
        syncTools::swapBoundaryFaceList(mesh, nbr);

        scalarField next(interior);
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        forAll(nei, facei)
        {
            const scalar both =
                min(interior[own[facei]], interior[nei[facei]]);
            next[own[facei]] = min(next[own[facei]], both);
            next[nei[facei]] = min(next[nei[facei]], both);
        }
        forAll(nbr, bfacei)
        {
            const label celli =
                mesh.faceOwner()[mesh.nInternalFaces() + bfacei];
            next[celli] = min(next[celli], nbr[bfacei]);
        }
        interior.transfer(next);
    }

    for (surfaceScalarField* phik = &phi; phik; )
    {
        pcorr = dimensionedScalar(pcorr.dimensions(), Zero);

        volScalarField divPhi(fvc::div(*phik));
        divPhi.primitiveFieldRef() *= interior;

        fvScalarMatrix pcorrEqn
        (
            fvm::laplacian(mobility, pcorr) == divPhi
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
