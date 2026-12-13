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
else if (ddtCorrLimit == "ode" || ddtCorrLimit == "odePos")
{
    // Face form of the old-deviation recursion (ddtcorr_stab2): with
    // Kf = 1/(b0/dt + af), af a face value of the spatial diagonal
    // a = A - b0/dt, the deviation obeys (with ddtCorrE) the BDF2 (Euler)
    // discretisation of  dd/dt = -af d - (snGrad(p)|Sf| - interpolate(grad p).Sf)
    // exactly; interpolate(rAU) differs from 1/(b0/dt + interpolate(a)) by
    // O(dt^2 da^2) and the stock pressure part by w(1-w) drAU d(grad p): both
    // first order in dt where a jumps between neighbours (2:1 faces).
    //   ode    : af = interpolate(a)            (stock limit, unstable for a < 0)
    //   odePos : af = interpolate(a - min(convA, 0)), the negative convective
    //            diagonal of linear interpolation at 2:1 inflow faces removed
    volScalarField aS(1.0/rAU - ddtA);
    if (ddtCorrLimit == "odePos")
    {
        aS -= min(convA, dimensionedScalar(convA.dimensions(), Zero));
    }
    Kf = 1.0/(fvc::interpolate(ddtA) + fvc::interpolate(aS));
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

if (pimple.finalIter() && pimple.dict().getOrDefault<bool>("ddtCorrDiagInfo", false))
{
    // Parts of the spatial diagonal a = A - b0/dt: convective (convA) and the
    // rest (diffusion, boundary coefficients); minima and their locations
    const volScalarField aRest(1.0/rAU - ddtA - convA);
    auto minAt = [&](const scalarField& f, const word& nm)
    {
        label ci = -1; scalar m = GREAT;
        forAll(f, i) { if (f[i] < m) { m = f[i]; ci = i; } }
        const scalar gm = returnReduce(m, minOp<scalar>());
        vector pos(Zero);
        if (ci >= 0 && m == gm) pos = mesh.C()[ci];
        reduce(pos, sumOp<vector>());
        Info<< "  min " << nm << " " << gm << " at " << pos;
    };
    minAt(convA.primitiveField(), "convA");
    minAt(aRest.primitiveField(), "aRest");
    minAt((aRest + max(convA, dimensionedScalar(convA.dimensions(), Zero)))().primitiveField(), "aPos");
    // face gain of the limited coefficient: largest and its face
    const scalarField GK(Kf.primitiveField()*fvc::interpolate(ddtA)().primitiveField());
    label fi = -1; scalar m = -GREAT;
    forAll(GK, i) { if (GK[i] > m) { m = GK[i]; fi = i; } }
    const scalar gm = returnReduce(m, maxOp<scalar>());
    vector pos(Zero);
    if (fi >= 0 && m == gm) pos = mesh.Cf()[fi];
    reduce(pos, sumOp<vector>());
    Info<< "  max GK " << gm << " at " << pos << endl;
}

if (pimple.finalIter() && runTime.writeTime())
{
    volScalarField g("ddtGain", rAU*ddtA);
    g.write();
}
