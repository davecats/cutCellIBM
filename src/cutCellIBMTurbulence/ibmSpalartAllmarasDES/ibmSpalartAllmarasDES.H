/*---------------------------------------------------------------------------*\
    cutCellIBM: cut-cell immersed boundary method for OpenFOAM

Class
    Foam::LESModels::ibmSpalartAllmarasDDES
    Foam::LESModels::ibmSpalartAllmarasIDDES

Description
    Hybrid RANS-LES Spalart-Allmaras models (OpenFOAM's SpalartAllmarasDDES
    and SpalartAllmarasIDDES, unchanged coefficients, shielding and blending
    functions) whose nuTilda equation sees the immersed walls
    (ibmSpalartAllmarasBase). Their length scale dTilda blends the distance
    to the immersed walls with the filter width; it is evaluated with the
    velocity gradient over the fluid. IDDES needs the IDDES filter width,
    which takes the wall distance and its normal from wallDist as well:
    \verbatim
    system/fvSchemes:   wallDist { method ibmLevelSet; }
    constant/turbulenceProperties:
        simulationType LES;
        LES
        {
            model       ibmSpalartAllmarasIDDES;
            turbulence  on;
            delta       IDDESDelta;
            IDDESDeltaCoeffs { hmax maxDeltaxyz; }
        }
    \endverbatim
    With moving bodies the filter width is recomputed every step (OpenFOAM
    does it only when the mesh changes). wallDist { nRequired true; } avoids
    the warning of IDDESDelta about the wall normal.
    writeLengthScale true (in <model>Coeffs) writes the length scale dTilda
    (dTilda = y where the model is in its RANS branch).

    OpenFOAM v2112 and later (the virtual length scale of
    SpalartAllmarasBase); with v2106 the models stop with an error.

\*---------------------------------------------------------------------------*/

#ifndef ibmSpalartAllmarasDES_H
#define ibmSpalartAllmarasDES_H

#if (OPENFOAM >= 2112)

#include "LESeddyViscosity.H"
#include "SpalartAllmarasDES.H"
#include "SpalartAllmarasDDES.H"
#include "SpalartAllmarasIDDES.H"
#include "ibmSpalartAllmarasBase.H"

#define ibmSAHybridModel(Name, Base)                                           \
template<class BasicTurbulenceModel>                                           \
class Name                                                                     \
:                                                                              \
    public ibmSpalartAllmarasBase                                              \
    <                                                                          \
        BasicTurbulenceModel,                                                  \
        Base<BasicTurbulenceModel>,                                            \
        DESModel<BasicTurbulenceModel>                                         \
    >                                                                          \
{                                                                              \
public:                                                                        \
                                                                               \
    typedef typename BasicTurbulenceModel::alphaField alphaField;              \
    typedef typename BasicTurbulenceModel::rhoField rhoField;                  \
    typedef typename BasicTurbulenceModel::transportModel transportModel;      \
                                                                               \
    TypeName(#Name);                                                           \
                                                                               \
    Name                                                                       \
    (                                                                          \
        const alphaField& alpha,                                               \
        const rhoField& rho,                                                   \
        const volVectorField& U,                                               \
        const surfaceScalarField& alphaRhoPhi,                                 \
        const surfaceScalarField& phi,                                         \
        const transportModel& transport,                                       \
        const word& propertiesName = turbulenceModel::propertiesName,          \
        const word& type = typeName                                            \
    )                                                                          \
    :                                                                          \
        ibmSpalartAllmarasBase                                                 \
        <                                                                      \
            BasicTurbulenceModel,                                              \
            Base<BasicTurbulenceModel>,                                        \
            DESModel<BasicTurbulenceModel>                                     \
        >                                                                      \
        (                                                                      \
            alpha, rho, U, alphaRhoPhi, phi, transport, propertiesName, type   \
        )                                                                      \
    {                                                                          \
        if (type == typeName)                                                  \
        {                                                                      \
            this->printCoeffs(type);                                           \
        }                                                                      \
    }                                                                          \
                                                                               \
    virtual ~Name() = default;                                                 \
                                                                               \
protected:                                                                     \
                                                                               \
    /* OpenFOAM recomputes the filter width only when the mesh changes   */    \
    /* (IDDESDelta::correct); immersed bodies move on a fixed mesh, and  */    \
    /* the wall distance and its normal of IDDESDelta follow them        */    \
    /* (wallDist, ibmLevelSet): recompute it, as read() does             */    \
    virtual void correctFilterWidth()                                          \
    {                                                                          \
        if (this->ibm_.moving() && !this->mesh_.changing())                    \
        {                                                                      \
            this->delta_().read(this->LESDict_);                               \
        }                                                                      \
    }                                                                          \
};

namespace Foam
{
namespace LESModels
{

ibmSAHybridModel(ibmSpalartAllmarasDDES, SpalartAllmarasDDES)
ibmSAHybridModel(ibmSpalartAllmarasIDDES, SpalartAllmarasIDDES)

} // End namespace LESModels
} // End namespace Foam

#undef ibmSAHybridModel

#else

// v2106: the names are known, the models stop with a clear message
#include "LESeddyViscosity.H"
#include "Smagorinsky.H"

#define ibmSAHybridStub(Name)                                                  \
template<class BasicTurbulenceModel>                                           \
class Name                                                                     \
:                                                                              \
    public Smagorinsky<BasicTurbulenceModel>                                   \
{                                                                              \
public:                                                                        \
                                                                               \
    typedef typename BasicTurbulenceModel::alphaField alphaField;              \
    typedef typename BasicTurbulenceModel::rhoField rhoField;                  \
    typedef typename BasicTurbulenceModel::transportModel transportModel;      \
                                                                               \
    TypeName(#Name);                                                           \
                                                                               \
    Name                                                                       \
    (                                                                          \
        const alphaField& alpha,                                               \
        const rhoField& rho,                                                   \
        const volVectorField& U,                                               \
        const surfaceScalarField& alphaRhoPhi,                                 \
        const surfaceScalarField& phi,                                         \
        const transportModel& transport,                                       \
        const word& propertiesName = turbulenceModel::propertiesName,          \
        const word& type = typeName                                            \
    )                                                                          \
    :                                                                          \
        Smagorinsky<BasicTurbulenceModel>                                      \
        (alpha, rho, U, alphaRhoPhi, phi, transport, propertiesName, type)     \
    {                                                                          \
        FatalErrorInFunction                                                   \
            << #Name " needs OpenFOAM v2112 or later (the virtual length "     \
            << "scale of SpalartAllmarasBase); ibmSpalartAllmaras (RAS) "      \
            << "works with this version" << exit(FatalError);                  \
    }                                                                          \
                                                                               \
    virtual ~Name() = default;                                                 \
};

namespace Foam
{
namespace LESModels
{

ibmSAHybridStub(ibmSpalartAllmarasDDES)
ibmSAHybridStub(ibmSpalartAllmarasIDDES)

} // End namespace LESModels
} // End namespace Foam

#undef ibmSAHybridStub

#endif

#endif
