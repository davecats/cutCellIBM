// Solve the Momentum equation

MRF.correctBoundaryVelocity(U);

tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(U) + fvm::div(phi, U)
  + MRF.DDt(U)
  + turbulence->divDevReff(U)
 ==
    fvOptions(U)
);
fvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

fvOptions.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve(UEqn == -fvc::grad(p));

    fvOptions.correct(U);
}

// Convective part of the momentum diagonal per unit volume (as UEqn.A(): with
// the coupled-patch coefficients), from the flux UEqn was built with
volScalarField convA
(
    IOobject("convA", runTime.timeName(), mesh),
    fvm::div(phi, U)().A()
);
