Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Immersed boundary geometry (constant/ibmProperties)
cutCellGeometry ibm(mesh);

// A static solid carries neither velocity nor pressure. With moving bodies
// the initial field is kept as given: the solid interior is driven to the
// body velocity by the blanking source from the first step on, and a
// free stream u = u_b stays exact only if the solid starts at u_b too.
if (!ibm.moving())
{
    ibm.zeroSolid(U);
    ibm.zeroSolid(p);
}
else
{
    // zeroSolid also evaluates the patches; here only that: the coupled
    // patch values as read are not the neighbour values on a processorCyclic
    // patch made by decomposePar (the face values of the serial cyclic patch)
    U.correctBoundaryConditions();
    p.correctBoundaryConditions();
}

Info<< "Reading/calculating face flux field phi\n" << endl;
surfaceScalarField phi
(
    IOobject
    (
        "phi",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    ibm.flux(U)
);

// Store the old flux levels now. Created on the first request, they would
// be copies of the flux the step has already put on the new geometry of the
// moving bodies (phi = ibm.flux(U) before ddtCorr), scaled to the new wet
// area a second time by ddtCorr in the first step, and for backward the
// level two steps back a copy of the last one in the second step (free
// stream around a translating cylinder with ddtCorr: 8.7e-4 after the first
// step, Euler and backward alike; now round-off). Static bodies: the same
// values as before (phi is not reassigned before ddtCorr)
phi.oldTime().oldTime();


label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, pimple.dict(), pRefCell, pRefValue);
ibm.checkRefCell(pRefCell);
mesh.setFluxRequired(p.name());

// With moving bodies the reference cell may be swallowed by a body; the
// user's choice is kept while it is fluid, else the farthest fluid cell
// (found again after an adaptive refinement)
label pRefCellUser = pRefCell;
(void)pRefCellUser;


singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

// Turbulent flow: the wall traction takes the wall viscosity of the immersed
// wall treatment (cutCellGeometry::wallViscosity) and the transpose part of
// the viscous stress is added; laminar flow is unchanged
const bool ibmTurbulent =
    mesh.lookupObject<IOdictionary>("turbulenceProperties")
        .get<word>("simulationType") != "laminar";

if (ibmTurbulent && turbulence->type().substr(0, 3) != "ibm")
{
    WarningInFunction
        << "The turbulence model " << turbulence->type() << " does not see the"
        << " immersed walls (its equations, wall distance and wall conditions"
        << " ignore them). Use an ibm model, e.g. ibmSpalartAllmaras, with"
        << " libs (\"libcutCellIBMTurbulence.so\");" << endl;
}

#include "createFvOptions.H"

// Passive scalars of constant/scalarTransportProperties (empty if absent)
ibmScalarTransportList scalars(ibm, phi, fvOptions);
