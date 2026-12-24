/*---------------------------------------------------------------------------*\
    cutCellIBM: cut-cell immersed boundary method for OpenFOAM

Class
    Foam::RASModels::ibmSpalartAllmaras

Description
    Spalart-Allmaras RAS model (OpenFOAM's SpalartAllmaras, unchanged
    coefficients and closure functions) whose nuTilda equation sees the
    immersed walls of the cut-cell geometry (ibmSpalartAllmarasBase: the
    equation, the wall law of unresolved walls, SA-neg). The length scale is
    the wall distance to the immersed walls:
    \verbatim
    system/fvSchemes:   wallDist { method ibmLevelSet; }
    constant/turbulenceProperties:
        simulationType RAS;
        RAS { model ibmSpalartAllmaras; turbulence on; }
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef ibmSpalartAllmaras_H
#define ibmSpalartAllmaras_H

#include "SpalartAllmaras.H"
#include "ibmSpalartAllmarasBase.H"

namespace Foam
{
namespace RASModels
{

template<class BasicTurbulenceModel>
class ibmSpalartAllmaras
:
    public ibmSpalartAllmarasBase
    <
        BasicTurbulenceModel,
        SpalartAllmaras<BasicTurbulenceModel>,
        eddyViscosity<RASModel<BasicTurbulenceModel>>
    >
{
public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;

    TypeName("ibmSpalartAllmaras");

    ibmSpalartAllmaras
    (
        const alphaField& alpha,
        const rhoField& rho,
        const volVectorField& U,
        const surfaceScalarField& alphaRhoPhi,
        const surfaceScalarField& phi,
        const transportModel& transport,
        const word& propertiesName = turbulenceModel::propertiesName,
        const word& type = typeName
    )
    :
        ibmSpalartAllmarasBase
        <
            BasicTurbulenceModel,
            SpalartAllmaras<BasicTurbulenceModel>,
            eddyViscosity<RASModel<BasicTurbulenceModel>>
        >
        (
            alpha, rho, U, alphaRhoPhi, phi, transport, propertiesName, type
        )
    {
        if (type == typeName)
        {
            this->printCoeffs(type);
        }
    }

    virtual ~ibmSpalartAllmaras() = default;
};

} // End namespace RASModels
} // End namespace Foam

#endif
