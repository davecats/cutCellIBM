{
    // A and H of the merged control volumes for linked small cut cells
    tmp<volScalarField> tA(UEqn.A());
    tmp<volVectorField> tH(UEqn.H());
    // Gradient increments of ibmMeanVelocityForce in this corrector
    fv::ibmMeanVelocityForce::addCorrectorSources(fvOptions, tH.ref());
    ibm.mergeA(UEqn, tA.ref());
    ibm.mergeH(UEqn, tH.ref());
    if (tU0.valid())
    {
        // The merged diagonal sums the relaxed diagonals of the group cells
        // and the unrelaxed coefficients of the link faces between them, so
        // rAU of a group is not alpha_U times an alpha_U-independent
        // coefficient and the relaxation-independent flux (UEqn.H) would
        // leave the groups alpha_U-dependent. Relaxing the link-face
        // coefficients as well (with U of the start of the iteration in H,
        // which keeps A and H an exact split and vanishes at convergence)
        // relaxes the merged equation as a whole.
        volScalarField dA(0*tA());
        ibm.mergeA(UEqn, dA);
        dA *= 1/alphaU - 1;
        tA.ref() += dA;
        tH.ref() += dA*tU0();
    }
    volScalarField rAU(1.0/tA);
    volVectorField HbyA(constrainHbyA(rAU*tH, U, p));
    surfaceScalarField phiHbyA("phiHbyA", ibm.flux(HbyA));
    if (alphaU < 1)
    {
        // Relaxation-independent Rhie-Chow (UEqn.H)
        phiHbyA += tphiRelax;
    }
    adjustPhi(phiHbyA, U, p);

    tmp<volScalarField> rAtU(rAU);

    if (simple.consistent())
    {
        // SIMPLEC mobility 1/(A - H1); the floor only guards against a
        // vanishing denominator (simpleFoam has none)
        tmp<volScalarField> H1(UEqn.H1());
        ibm.mergeA(UEqn, H1.ref());
        rAtU = 1.0/max(1.0/rAU - H1, 1e-3/rAU);
        phiHbyA +=
            ibm.thetaInterpolate(rAtU() - rAU)*fvc::snGrad(p)*mesh.magSf();
        volVectorField gradp(ibm.grad(p));
        ibm.groupMean(gradp);
        HbyA -= (rAU - rAtU())*gradp;
    }

    tUEqn.clear();

    // Update the pressure BCs to ensure flux consistency
    constrainPressure(p, U, phiHbyA, rAtU());

    // Non-orthogonal pressure corrector loop
    while (simple.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn
        (
            fvm::laplacian(ibm.thetaInterpolate(rAtU()), p)
         ==
            fvc::div(phiHbyA)
        );

        ibm.constrainPressure(pEqn);
        ibm.linkCells(pEqn);
        pEqn.setReference(pRefCell, pRefValue);

        pEqn.solve();

        if (simple.finalNonOrthogonalIter())
        {
            phi = phiHbyA - pEqn.flux();
            ibm.syncCoupledFlux(phi);
        }
    }

    #include "continuityErrs.H"

    // Explicitly relax pressure for momentum corrector
    p.relax();

    // Momentum corrector
    // Pressure force over the cell volume, merged for linked small cut cells
    volVectorField gradp(ibm.grad(p));
    ibm.groupMean(gradp);
    U = HbyA - rAtU()*gradp;
    U.correctBoundaryConditions();
    fvOptions.correct(U);
}
