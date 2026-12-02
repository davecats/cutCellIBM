/*---------------------------------------------------------------------------*\
    cutCellIBM: cut-cell immersed boundary method for OpenFOAM

Class
    Foam::ibmSpalartAllmarasBase

Description
    The nuTilda equation of the Spalart-Allmaras family on the cut mesh,
    shared by the RAS model (ibmSpalartAllmaras) and the hybrid RANS-LES
    models (ibmSpalartAllmarasDDES, ibmSpalartAllmarasIDDES). SAModel is the
    OpenFOAM model whose closure functions are kept (SpalartAllmaras,
    SpalartAllmarasDDES, SpalartAllmarasIDDES), EddyBase the eddy-viscosity
    base it derives from (whose correct() updates the LES filter width):

        ddt(alpha nuTilda) + div(phi, nuTilda)
      - div(theta (nu + nuTilda)/sigma grad nuTilda)       (wet faces only)
      + nu/sigma Awall/dWall nuTilda                        (nuTilda_w = 0)
      - Cb2/sigma alpha |grad nuTilda|^2
      = alpha Cb1 Stilda nuTilda - alpha Cw1 fw (nuTilda/dTilda)^2

    with alpha, theta the fluid fractions, phi the solver's wet-face flux,
    the Dirichlet wall term on the no-slip walls (zero gradient on free-slip
    walls), blanking of the solid cells, and the gradients of U and nuTilda
    averaged over the fluid with their wall values (the wall velocity, 0).

    The length scale dTilda is the model's own (the virtual dTilda of
    OpenFOAM's SpalartAllmarasBase, v2112 and later): the wall distance y
    for RAS, the DDES/IDDES blend of y and the filter width for the hybrid
    models, evaluated with the velocity gradient over the fluid. The wall
    distance must come from the immersed walls:
    \verbatim
    system/fvSchemes:   wallDist { method ibmLevelSet; }
    \endverbatim
    The wall shear of the momentum equation (wall functions) is a matter of
    the solver (cutCellGeometry::wallViscosity); nut is nuTilda fv1 as in
    the body-fitted model.

    On walls the mesh does not resolve (wallFunction spalartAllmaras),
    nuTilda of the wall cells is drawn towards the model's own wall
    solution, nuTilda = kappa u_tau y, which holds through the viscous
    sublayer and the log layer alike, with the weight w of the wall law from
    the cell size in wall units (cutCellGeometry::wallLaw; hPlusResolved,
    hPlusModelled in ibmProperties): w = 0 leaves resolved walls alone,
    w = 1 fixes the value where the wall-cell gradients cannot carry the
    production of the log layer.

    Negative nuTilda (negativeNuTilda true, the default): the SA-neg model
    of Allmaras, Johnson & Spalart (ICCFD7-1902, 2012). Where nuTilda < 0
    the production is Cb1 (1 - Ct3) Omega nuTilda, the destruction
    -Cw1 (nuTilda/dTilda)^2 (it drives nuTilda back to zero), the
    diffusivity (nu + fn nuTilda)/sigma with fn = (Cn1 + chi^3)/(Cn1 - chi^3),
    and nut = 0; nuTilda is not clipped. Where nuTilda >= 0 the model is the
    standard one, unchanged to the bit. Clipping (negativeNuTilda false,
    the base model) leaves a residual that does not converge where the
    solution wants to undershoot, e.g. at the edge of a wake on a stretched
    mesh.
    \verbatim
    <model>Coeffs { negativeNuTilda true; Ct3 1.2; Cn1 16; }
    \endverbatim

    The trip term ft2 of the base model is not included (ft2 false, the
    OpenFOAM default; the model stops if it is switched on).

\*---------------------------------------------------------------------------*/

#ifndef ibmSpalartAllmarasBase_H
#define ibmSpalartAllmarasBase_H

#include "volFields.H"
#include "Switch.H"
#include "dimensionedScalar.H"

namespace Foam
{

class cutCellGeometry;

template<class BasicTurbulenceModel, class SAModel, class EddyBase>
class ibmSpalartAllmarasBase
:
    public SAModel
{
protected:

        //- The cut-cell geometry of the immersed bodies
        const cutCellGeometry& ibm_;

        //- SA-neg: negative nuTilda allowed (no clipping)
        Switch negative_;

        //- SA-neg coefficients
        dimensionedScalar Ct3_;
        dimensionedScalar Cn1_;

        //- Write the length scale dTilda (v2112 and later)
        Switch writeLengthScale_;

        //- Wall velocity of every cell (zero for bodies at rest)
        tmp<vectorField> wallVelocity() const;

        //- Diffusivity of nuTilda, (nu + fn nuTilda)/sigma (SA-neg)
        tmp<volScalarField> DnuTildaEffNeg() const;

        //- Velocity gradient over the fluid with the wall velocity on the
        //  immersed walls, averaged over each linked group
        tmp<volTensorField> ibmGradU() const;

        //- nut = nuTilda fv1, zero where nuTilda < 0
        virtual void correctNut();

        //- Update the LES filter width after the base update (hybrid
        //  models with moving bodies; nothing for RAS)
        virtual void correctFilterWidth()
        {}

private:

    ibmSpalartAllmarasBase(const ibmSpalartAllmarasBase&) = delete;
    void operator=(const ibmSpalartAllmarasBase&) = delete;

public:

    typedef typename SAModel::alphaField alphaField;
    typedef typename SAModel::rhoField rhoField;
    typedef typename SAModel::transportModel transportModel;

    ibmSpalartAllmarasBase
    (
        const alphaField& alpha,
        const rhoField& rho,
        const volVectorField& U,
        const surfaceScalarField& alphaRhoPhi,
        const surfaceScalarField& phi,
        const transportModel& transport,
        const word& propertiesName,
        const word& type
    );

    virtual ~ibmSpalartAllmarasBase() = default;

    //- Re-read the coefficients
    virtual bool read();

    //- Solve the nuTilda equation on the cut mesh and update nut
    virtual void correct();
};

} // End namespace Foam

#ifdef NoRepository
    #include "ibmSpalartAllmarasBase.C"
#endif

#endif
