// ddtCorr face coefficient Kf (replaces interpolate(rAU)); options in PIMPLE:
//   ddtCorrLimit none     : Kf = interpolate(rAU) (stock)
//                gain     : Kf = min(rAUf, 1/ddtAf), face gain <= 1
//                gainDiff : Kf = min(rAUf, interpolate(1/(A - min(convA, 0)))),
//                           i.e. rAU without the negative part of the
//                           convective diagonal (diffusion damping kept)
//                scale    : Kf = rAUf*ddtCorrScale (constant factor, test)
const word ddtCorrLimit
(
    pimple.dict().getOrDefault<word>("ddtCorrLimit", "none")
);

volScalarField ddtA
(
    IOobject("ddtA", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar(dimless/dimTime, Zero),
    fvPatchFieldBase::zeroGradientType()
);
{
    tmp<fvVectorMatrix> tddt(fvm::ddt(U));
    ddtA.primitiveFieldRef() = tddt().diag()/mesh.V();
    ddtA.correctBoundaryConditions();
}

const surfaceScalarField rAUf(fvc::interpolate(rAU));
surfaceScalarField Kf("Kf", rAUf);

if (ddtCorrLimit == "gain")
{
    Kf = min(rAUf, 1.0/fvc::interpolate(ddtA));
}
else if (ddtCorrLimit == "gainDiff")
{
    volScalarField rAUd(1.0/(1.0/rAU - min(convA, dimensionedScalar(convA.dimensions(), Zero))));
    Kf = min(rAUf, fvc::interpolate(rAUd));
}
else if (ddtCorrLimit == "scale")
{
    Kf *= pimple.dict().get<scalar>("ddtCorrScale");
}
else if (ddtCorrLimit != "none")
{
    FatalErrorInFunction << "ddtCorrLimit " << ddtCorrLimit << exit(FatalError);
}

if (pimple.finalIter())
{
    const scalarField G(rAUf.primitiveField()*fvc::interpolate(ddtA)().primitiveField());
    const scalarField GK(Kf.primitiveField()*fvc::interpolate(ddtA)().primitiveField());
    label nG = 0;
    forAll(G, facei) { if (G[facei] > 1) ++nG; }
    Info<< "ddtCorr face gain rAUf*b0/dt: max " << gMax(G) << " min " << gMin(G)
        << " faces > 1: " << returnReduce(nG, sumOp<label>())
        << "; with limit " << ddtCorrLimit << ": max " << gMax(GK) << endl;
}

if (pimple.finalIter() && runTime.writeTime())
{
    volScalarField g("ddtGain", rAU*ddtA);
    g.write();
}
