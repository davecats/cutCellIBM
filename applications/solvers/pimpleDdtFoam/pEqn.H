volScalarField rAU(1.0/UEqn.A());
volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p));
surfaceScalarField phiHbyA("phiHbyA", fvc::flux(HbyA));

if (pimple.ddtCorr())
{
    // Research (ddtcorr_stab): the old-deviation recursion of the Rhie-Chow
    // flux, d^{n+1} = rAUf (b0 d^n - b00 d^{n-1})/dt + pressure terms, has the
    // face gain G = rAUf b0/dt. G > 1 where the momentum diagonal is below the
    // time-derivative diagonal (negative convective diagonal of linear
    // interpolation with unequal weights at 2:1 faces).
    #include "ddtCorrStab.H"
    if (pimple.dict().getOrDefault<bool>("ddtCorrEuler1", false))
    {
        // Euler form with the full old-flux correction (coefficient 1;
        // OpenFOAM's Euler scheme does not read a ddtPhiCoeff)
        phiHbyA += Kf*(phi.oldTime() - fvc::flux(U.oldTime()))/runTime.deltaT();
    }
    else
    {
        phiHbyA += MRF.zeroFilter(Kf*fvc::ddtCorr(U, phi, Uf));
    }
    if (pimple.dict().getOrDefault<bool>("ddtCorrE", false))
    {
        // Pressure part of the deviation made Kf (snGrad(p)|Sf| - interpolate(grad p).Sf)
        // (lagged p; at convergence of the outer iterations exact):
        // E = rAUf snGrad(p)|Sf| - interpolate(rAU grad p).Sf - Kf P_f
        const volVectorField gradp(fvc::grad(p));
        const surfaceScalarField snGp(fvc::snGrad(p)*mesh.magSf());
        phiHbyA +=
            rAUf*snGp - fvc::flux(rAU*gradp)
          - Kf*(snGp - fvc::flux(gradp));
    }
}


MRF.makeRelative(phiHbyA);

if (p.needReference())
{
    fvc::makeRelative(phiHbyA, U);
    adjustPhi(phiHbyA, U, p);
    fvc::makeAbsolute(phiHbyA, U);
}

tmp<volScalarField> rAtU(rAU);

if (pimple.consistent())
{
    rAtU = 1.0/max(1.0/rAU - UEqn.H1(), 0.1/rAU);
    phiHbyA +=
        fvc::interpolate(rAtU() - rAU)*fvc::snGrad(p)*mesh.magSf();
    HbyA -= (rAU - rAtU())*fvc::grad(p);
}

if (pimple.nCorrPISO() <= 1)
{
    tUEqn.clear();
}

// Update the pressure BCs to ensure flux consistency
constrainPressure(p, U, phiHbyA, rAtU(), MRF);

// Non-orthogonal pressure corrector loop
while (pimple.correctNonOrthogonal())
{
    fvScalarMatrix pEqn
    (
        fvm::laplacian(rAtU(), p) == fvc::div(phiHbyA)
    );

    pEqn.setReference(pRefCell, pRefValue);

    pEqn.solve(p.select(pimple.finalInnerIter()));

    if (pimple.finalNonOrthogonalIter())
    {
        phi = phiHbyA - pEqn.flux();
    }
}

#include "continuityErrs.H"

// Explicitly relax pressure for momentum corrector
p.relax();

U = HbyA - rAtU*fvc::grad(p);
U.correctBoundaryConditions();
fvOptions.correct(U);

// Correct Uf if the mesh is moving
fvc::correctUf(Uf, U, phi);

// Make the fluxes relative to the mesh motion
fvc::makeRelative(phi, U);
