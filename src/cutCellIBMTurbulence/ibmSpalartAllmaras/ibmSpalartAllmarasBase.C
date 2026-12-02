#include "ibmSpalartAllmarasBase.H"
#include "cutCellGeometry.H"
#include "fvOptions.H"
#include "bound.H"
#include "fvm.H"

namespace Foam
{

template<class BasicTurbulenceModel, class SAModel, class EddyBase>
ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::ibmSpalartAllmarasBase
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName,
    const word& type
)
:
    SAModel(alpha, rho, U, alphaRhoPhi, phi, transport, propertiesName, type),
    ibm_
    (
        this->mesh_.template lookupObject<cutCellGeometry>("ibmProperties")
    ),
    negative_
    (
        Switch::getOrAddToDict("negativeNuTilda", this->coeffDict_, true)
    ),
    Ct3_
    (
        dimensioned<scalar>::getOrAddToDict("Ct3", this->coeffDict_, 1.2)
    ),
    Cn1_
    (
        dimensioned<scalar>::getOrAddToDict("Cn1", this->coeffDict_, 16)
    ),
    writeLengthScale_
    (
        this->coeffDict_.template getOrDefault<Switch>("writeLengthScale", false)
    )
{
    const word method
    (
        this->mesh_.schemesDict().subOrEmptyDict("wallDist")
            .template getOrDefault<word>("method", "meshWave")
    );
    if (method != "ibmLevelSet")
    {
        FatalErrorInFunction
            << type << " needs the distance to the immersed walls: set "
            << "wallDist { method ibmLevelSet; } in system/fvSchemes "
            << "(found " << method << ")" << exit(FatalError);
    }

    #if (OPENFOAM >= 2112)
    if (this->ft2_)
    {
        FatalErrorInFunction
            << type << ": the trip term ft2 is not implemented with the "
            << "immersed walls (set ft2 false)" << exit(FatalError);
    }
    #endif

    // The coupled patch values as read are not the neighbour values on a
    // processorCyclic patch made by decomposePar (it writes the face values
    // of the serial cyclic patch): evaluate them before the first use, as
    // zeroSolid does for U and p. On every other patch this is the
    // evaluation that ends each correct() (NeoN port session, 2026-12-01:
    // 2 ranks cutting a cyclic pair against serial 1.7e-4 after 3 iterations)
    this->nuTilda_.correctBoundaryConditions();
}


template<class BasicTurbulenceModel, class SAModel, class EddyBase>
tmp<vectorField>
ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::wallVelocity() const
{
    if (ibm_.wallVelocity())
    {
        return tmp<vectorField>(new vectorField(ibm_.Ub().primitiveField()));
    }
    return tmp<vectorField>(new vectorField(this->mesh_.nCells(), Zero));
}


template<class BasicTurbulenceModel, class SAModel, class EddyBase>
tmp<volTensorField>
ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::ibmGradU() const
{
    // With linked small cut cells the gradients are averaged over each
    // merged group; with its common wall distance and its linked values,
    // every cell of a group then has the source density of the merged cell
    tmp<volTensorField> tgradU(ibm_.fluidGrad(this->U_, wallVelocity()()));
    ibm_.groupAverage(tgradU.ref().primitiveFieldRef());
    return tgradU;
}


template<class BasicTurbulenceModel, class SAModel, class EddyBase>
bool ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::read()
{
    if (SAModel::read())
    {
        negative_.readIfPresent("negativeNuTilda", this->coeffDict());
        Ct3_.readIfPresent(this->coeffDict());
        Cn1_.readIfPresent(this->coeffDict());
        writeLengthScale_.readIfPresent("writeLengthScale", this->coeffDict());
        return true;
    }
    return false;
}


template<class BasicTurbulenceModel, class SAModel, class EddyBase>
tmp<volScalarField>
ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::DnuTildaEffNeg() const
{
    // fn = 1 for chi >= 0 (exactly: the base diffusivity), and
    // (Cn1 + chi^3)/(Cn1 - chi^3) for chi < 0 (denominator >= Cn1)
    const volScalarField chi(this->chi());
    const volScalarField chiNeg(min(chi, dimensionedScalar(dimless, Zero)));
    const volScalarField fn
    (
        pos0(chi) + neg(chi)*(Cn1_ + pow3(chiNeg))/(Cn1_ - pow3(chiNeg))
    );
    return tmp<volScalarField>::New
    (
        "DnuTildaEff",
        (this->nu() + this->nuTilda_*fn)/this->sigmaNut_
    );
}


template<class BasicTurbulenceModel, class SAModel, class EddyBase>
void ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::correctNut()
{
    // nut = nuTilda fv1 where nuTilda >= 0 (fv1 of chi >= 0, which is
    // regular), zero where it is negative
    const volScalarField chi(this->chi());
    this->nut_ =
        max(this->nuTilda_, dimensionedScalar(this->nuTilda_.dimensions(), Zero))
       *this->fv1(max(chi, dimensionedScalar(dimless, Zero)));
    this->nut_.correctBoundaryConditions();
    fv::options::New(this->mesh_).correct(this->nut_);

    // The thermal diffusivity of the underlying turbulence model
    BasicTurbulenceModel::correctNut();
}


template<class BasicTurbulenceModel, class SAModel, class EddyBase>
void ibmSpalartAllmarasBase<BasicTurbulenceModel, SAModel, EddyBase>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    {
        fv::options& fvOptions(fv::options::New(this->mesh_));

        // The eddy-viscosity base (for the hybrid models also the LES
        // filter width, from the wall distance of the current geometry)
        EddyBase::correct();
        correctFilterWidth();

        volScalarField& nuTilda = this->nuTilda_;
        const volScalarField& alpha = ibm_.alpha();
        const volScalarField nu(this->nu());

        // chi >= 0 in the closure functions of the standard model (fv1 is
        // singular at chi^3 = -Cv1^3); unchanged where nuTilda >= 0
        const volScalarField chi
        (
            max(this->chi(), dimensionedScalar(dimless, Zero))
        );
        const volScalarField fv1(this->fv1(chi));

        // Velocity gradient over the fluid with the wall velocity on the
        // immersed wall (averaged over each merged group)
        const volTensorField gradU(ibmGradU());
        const volScalarField::Internal Omega
        (
            ::sqrt(scalar(2))*mag(skew(gradU()))
        );

        // The length scale and the modified vorticity of the model: the
        // wall distance for RAS, the DDES/IDDES blend for the hybrid models
        // (v2112 and later: the virtual functions of SpalartAllmarasBase,
        // called with the gradient over the fluid). For RAS dTilda is y and
        // Stilda the expression of the earlier versions below, to the bit.
        #if (OPENFOAM >= 2112)
        const volScalarField dTildaField(this->dTilda(chi, fv1, gradU));
        const volScalarField::Internal& dTilda = dTildaField();
        const volScalarField::Internal Stilda
        (
            this->Stilda(chi, fv1, gradU, dTildaField)()()
        );
        if (writeLengthScale_)
        {
            volScalarField* p =
                this->mesh_.template getObjectPtr<volScalarField>("dTilda");
            if (!p)
            {
                p = new volScalarField
                (
                    IOobject
                    (
                        "dTilda",
                        this->runTime_.timeName(),
                        this->mesh_,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    dTildaField
                );
                p->store();
            }
            else
            {
                *p = dTildaField;
            }
        }
        #else
        // v2106: the RAS model only; the wall distance on the cells (a
        // volScalarField::Internal in v2106)
        const volScalarField::Internal& dTilda = this->y_;
        const volScalarField::Internal fv2(this->fv2(chi(), fv1()));
        const volScalarField::Internal Stilda
        (
            max
            (
                Omega + fv2*nuTilda()/sqr(this->kappa_*dTilda),
                this->Cs_*Omega
            )
        );
        #endif

        // fw with the arithmetic of the base class (v2106 and v2412 alike),
        // with SA-neg from nuTilda >= 0: fw is not used where nuTilda < 0
        // (fwNeg below), but r is bounded only from above, and a negative
        // nuTilda over a tiny wall distance overflowed pow6(g) (|r| > 4e8:
        // a cell a moving body has just covered keeps its last fluid value
        // and gets the floored solid distance; oscillating cylinder,
        // 2026-12-01). Where nuTilda >= 0 the values are the base class's.
        volScalarField::Internal nur("nur", nuTilda());
        if (negative_)
        {
            nur.field() = max(nur.field(), scalar(0));
        }
        const volScalarField::Internal r
        (
            min
            (
                nur
               /(
                   max(Stilda, dimensionedScalar(Stilda.dimensions(), SMALL))
                  *sqr(this->kappa_*dTilda)
                ),
                scalar(10)
            )
        );
        const volScalarField::Internal g(r + this->Cw2_*(pow6(r) - r));
        const volScalarField::Internal fw
        (
            g*pow
            (
                (scalar(1) + pow6(this->Cw3_))/(pow6(g) + pow6(this->Cw3_)),
                scalar(1)/scalar(6)
            )
        );

        // nuTilda vanishes on the immersed no-slip walls
        volVectorField gradNuTilda
        (
            ibm_.fluidGrad(nuTilda, scalarField(this->mesh_.nCells(), Zero))
        );
        ibm_.groupAverage(gradNuTilda.primitiveFieldRef());

        // SA-neg where nuTilda < 0: production with Omega and (1 - Ct3),
        // destruction -Cw1 (nuTilda/dTilda)^2 (fw replaced by -1). Where
        // nuTilda >= 0 both factors are the standard ones to the bit.
        const volScalarField::Internal production
        (
            negative_
          ? volScalarField::Internal
            (
                pos0(nuTilda())*Stilda
              + neg(nuTilda())*(1 - Ct3_)*Omega
            )
          : Stilda
        );
        const volScalarField::Internal fwNeg
        (
            negative_
          ? volScalarField::Internal
            (
                pos0(nuTilda())*fw
              - neg(nuTilda())*dimensionedScalar(dimless, 1)
            )
          : fw
        );

        tmp<fvScalarMatrix> nuTildaEqn
        (
            fvm::ddt(alpha, nuTilda)
          + ibm_.convection(this->phi_, nuTilda)
          - fvm::laplacian
            (
                ibm_.thetaInterpolate
                (
                    negative_ ? DnuTildaEffNeg() : this->DnuTildaEff()
                ),
                nuTilda
            )
          + fvm::Sp(nu/this->sigmaNut_*ibm_.noSlipCoeff(), nuTilda)
          + fvm::Sp(nu/this->sigmaNut_*ibm_.blankCoeff(), nuTilda)
          - this->Cb2_/this->sigmaNut_*alpha*magSqr(gradNuTilda)
         ==
            this->Cb1_*alpha()*production*nuTilda()
          - fvm::Sp
            (
                this->Cw1_*alpha()*fwNeg*nuTilda()/sqr(dTilda),
                nuTilda
            )
          + fvOptions(nuTilda)
        );

        nuTildaEqn.ref().relax();

        // Wall cells of walls the mesh does not resolve: nuTilda towards
        // the wall solution of the model, kappa u_tau y, which holds down to
        // the wall (fv1 is built for it), with the weight w of the wall law
        // (cutCellGeometry::wallLaw): a conductance w/(1 - w) times the
        // diagonal, so w = 0 (resolved walls) leaves the equation unchanged
        // and w = 1 fixes the value. y is the wall distance itself (the
        // hybrid models are in their RANS branch in the wall cells)
        {
            scalarField uTau, w;
            ibm_.wallLaw(this->U_, nu, uTau, w);
            const scalarField& y = this->y_.field();
            // With the coefficients of the coupled faces: the same weight
            // in every decomposition
            const scalarField diag0(ibm_.coupledDiag(nuTildaEqn()));
            scalarField& diag = nuTildaEqn.ref().diag();
            scalarField& source = nuTildaEqn.ref().source();
            for (const label celli : ibm_.wallCells())
            {
                if (w[celli] <= 0) continue;
                const scalar c = diag0[celli]*w[celli]/max(1 - w[celli], 1e-3);
                diag[celli] += c;
                source[celli] += c*this->kappa_.value()*uTau[celli]*y[celli];
            }
        }

        ibm_.linkCells(nuTildaEqn.ref());
        fvOptions.constrain(nuTildaEqn.ref());
        solve(nuTildaEqn);
        fvOptions.correct(nuTilda);
        if (!negative_)
        {
            bound(nuTilda, dimensionedScalar(nuTilda.dimensions(), Zero));
        }
        nuTilda.correctBoundaryConditions();
    }

    this->correctNut();
}

} // End namespace Foam
