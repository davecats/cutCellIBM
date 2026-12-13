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

    shielding ZDES2020 (in <model>Coeffs) replaces the shielding function by
    the enhanced protection of Deck & Renard (2020), ibmZDESShielding.H:
    for DDES f_d, for IDDES its delay function f_dt (an extension of the
    paper); the default, shielding standard, is OpenFOAM's function to the
    bit. The turbulenceFields function object writes the shielding of the
    model as fd (DDES: f_P; IDDES: max(1 - f_dt,P, f_B), as OpenFOAM's).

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
#include "ibmZDESShielding.H"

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
        ,                                                                      \
        zdes_(this->coeffDict_)                                                \
    {                                                                          \
        if (type == typeName)                                                  \
        {                                                                      \
            this->printCoeffs(type);                                           \
            zdes_.print(type);                                                 \
        }                                                                      \
        if (zdes_.enhanced() && this->useSigma_)                               \
        {                                                                      \
            FatalErrorInFunction                                               \
                << type << ": shielding ZDES2020 is not implemented with "     \
                << "useSigma" << exit(FatalError);                             \
        }                                                                      \
        checkLowReCorrection(type);                                            \
    }                                                                          \
                                                                               \
    virtual ~Name() = default;                                                 \
                                                                               \
    virtual bool read()                                                        \
    {                                                                          \
        if                                                                     \
        (                                                                      \
            ibmSpalartAllmarasBase                                             \
            <                                                                  \
                BasicTurbulenceModel,                                          \
                Base<BasicTurbulenceModel>,                                    \
                DESModel<BasicTurbulenceModel>                                 \
            >::read()                                                          \
        )                                                                      \
        {                                                                      \
            zdes_.read(this->coeffDict());                                     \
            checkLowReCorrection(this->type());                                \
            return true;                                                       \
        }                                                                      \
        return false;                                                          \
    }                                                                          \
                                                                               \
    /* The shielding function of the model (turbulenceFields: fd) */          \
    virtual tmp<volScalarField> fd() const;                                    \
                                                                               \
protected:                                                                     \
                                                                               \
    /* OpenFOAM's SpalartAllmarasDES::psi returns 0 with lowReCorrection */    \
    /* false (field initialised with zero; v2212 to v2506): the LES length */  \
    /* would be 0. Refused, as by the NeoN port (user, 2026-12-13)       */    \
    void checkLowReCorrection(const word& type) const                          \
    {                                                                          \
        if (!this->lowReCorrection_)                                           \
        {                                                                      \
            FatalErrorInFunction                                               \
                << type << ": lowReCorrection false is not supported: "        \
                << "OpenFOAM's SpalartAllmarasDES::psi then returns 0 "        \
                << "(LES length scale 0)" << exit(FatalError);                 \
        }                                                                      \
    }                                                                          \
                                                                               \
    /* Enhanced protection of attached boundary layers (Deck & Renard) */     \
    ibmZDESShielding zdes_;                                                    \
                                                                               \
    /* The protection function from the model's first shielding     */    \
    tmp<volScalarField> fP(const volTensorField& gradU) const;                 \
                                                                               \
    /* IDDES: the blending function f_B (unused for DDES)            */    \
    tmp<volScalarField> fB() const;                                            \
                                                                               \
    /* The length scale, with the enhanced protection if selected */          \
    virtual tmp<volScalarField> dTilda                                         \
    (                                                                          \
        const volScalarField& chi,                                             \
        const volScalarField& fv1,                                             \
        const volTensorField& gradU                                            \
    ) const;                                                                   \
                                                                               \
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


// DDES: f_P from f_d(r_d), r_d = (nut + nu)/(|grad U| kappa^2 y^2)
template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasDDES<BasicTurbulenceModel>::fP
(
    const volTensorField& gradU
) const
{
    const volScalarField r(this->r(this->nuEff(), mag(gradU), this->y_));
    const volScalarField fd(1 - tanh(pow(this->Cd1_*r, this->Cd2_)));
    return zdes_.protection
    (
        this->ibm_, fd, r, this->Cd1_, this->Cd2_, gradU, this->nuTilda_,
        this->y_, this->kappa_
    );
}


template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasDDES<BasicTurbulenceModel>::dTilda
(
    const volScalarField& chi,
    const volScalarField& fv1,
    const volTensorField& gradU
) const
{
    if (!zdes_.enhanced())
    {
        return SpalartAllmarasDDES<BasicTurbulenceModel>::dTilda
        (
            chi, fv1, gradU
        );
    }
    // OpenFOAM's expression with f_P for f_d
    const volScalarField& lRAS(this->y_);
    const volScalarField lLES(this->lengthScaleLES(chi, fv1));
    const dimensionedScalar l0(dimLength, Zero);
    return max
    (
        lRAS - fP(gradU)*max(lRAS - lLES, l0),
        dimensionedScalar("small", dimLength, SMALL)
    );
}


template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasDDES<BasicTurbulenceModel>::fd() const
{
    // The function the length scale used: from the velocity gradient over
    // the fluid (OpenFOAM's fd() takes fvc::grad(U), which near immersed
    // walls is not what the model saw)
    const volTensorField gradU(this->ibmGradU());
    if (!zdes_.enhanced())
    {
        const volScalarField r(this->r(this->nuEff(), mag(gradU), this->y_));
        return 1 - tanh(pow(this->Cd1_*r, this->Cd2_));
    }
    return fP(gradU);
}


// IDDES: f_dt,P from f_dt(r_dt), r_dt = nut/(|grad U| kappa^2 y^2)
template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasIDDES<BasicTurbulenceModel>::fP
(
    const volTensorField& gradU
) const
{
    const volScalarField r(this->r(this->nut_, mag(gradU), this->y_));
    const volScalarField fdt(1 - tanh(pow(this->Cdt1_*r, this->Cdt2_)));
    return zdes_.protection
    (
        this->ibm_, fdt, r, this->Cdt1_, this->Cdt2_, gradU, this->nuTilda_,
        this->y_, this->kappa_
    );
}


template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasIDDES<BasicTurbulenceModel>::fB() const
{
    const volScalarField alpha
    (
        max(0.25 - this->y_/this->IDDESDelta_.hmax(), scalar(-5))
    );
    return min(2*pow(exp(sqr(alpha)), -9.0), scalar(1));
}


template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasIDDES<BasicTurbulenceModel>::dTilda
(
    const volScalarField& chi,
    const volScalarField& fv1,
    const volTensorField& gradU
) const
{
    if (!zdes_.enhanced())
    {
        return SpalartAllmarasIDDES<BasicTurbulenceModel>::dTilda
        (
            chi, fv1, gradU
        );
    }
    // OpenFOAM's expression (SpalartAllmarasIDDES::dTilda) with f_dt,P for
    // the delay function f_dt
    const volScalarField magGradU(mag(gradU));
    const volScalarField psi(this->psi(chi, fv1));
    const volScalarField& lRAS = this->y_;
    const volScalarField lLES(psi*this->CDES_*this->delta());
    const volScalarField fdTilda(max(1 - fP(gradU), fB()));

    if (this->fe_)
    {
        const volScalarField alpha
        (
            max(0.25 - this->y_/this->IDDESDelta_.hmax(), scalar(-5))
        );
        const volScalarField expTerm(exp(sqr(alpha)));
        const volScalarField fe1
        (
            2*(pow(expTerm, -9.) + pos0(alpha)*(pow(expTerm, -11.09) - pow(expTerm, -9.)))
        );
        const volScalarField ft
        (
            tanh(pow3(sqr(this->Ct_)*this->r(this->nut_, magGradU, this->y_)))
        );
        const volScalarField fl
        (
            tanh(pow(sqr(this->Cl_)*this->r(this->nu(), magGradU, this->y_), 10))
        );
        const volScalarField fe(max(fe1 - 1, scalar(0))*psi*(1 - max(ft, fl)));
        return max
        (
            fdTilda*(1 + fe)*lRAS + (1 - fdTilda)*lLES,
            dimensionedScalar("SMALL", dimLength, SMALL)
        );
    }
    return max
    (
        lLES + fdTilda*(lRAS - lLES),
        dimensionedScalar("SMALL", dimLength, SMALL)
    );
}


template<class BasicTurbulenceModel>
tmp<volScalarField> ibmSpalartAllmarasIDDES<BasicTurbulenceModel>::fd() const
{
    // As for DDES: from the velocity gradient over the fluid
    const volTensorField gradU(this->ibmGradU());
    if (!zdes_.enhanced())
    {
        const volScalarField r(this->r(this->nut_, mag(gradU), this->y_));
        return max(tanh(pow(this->Cdt1_*r, this->Cdt2_)), fB());
    }
    return max(1 - fP(gradU), fB());
}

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
