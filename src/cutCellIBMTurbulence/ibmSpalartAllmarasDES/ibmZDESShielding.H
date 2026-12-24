/*---------------------------------------------------------------------------*\
    cutCellIBM: cut-cell immersed boundary method for OpenFOAM

Class
    Foam::ibmZDESShielding

Description
    The enhanced protection of attached boundary layers of Deck & Renard,
    ZDES mode 2 (2020), J. Comput. Phys. 400 (2020) 108970, Appendix A, as
    an option of the shielding function of ibmSpalartAllmarasDDES and
    ibmSpalartAllmarasIDDES (the shielding only: the LES branch of the
    models, filter width and near-wall functions, is unchanged):

        f_P   = f_d [1 - (1 - f_P2) f_R(G_omega)]                     (A.4)
        f_P2  = f_d(G_nu) [ f_d(beta r)/f_d(r) if usefP2 ]       (A.7, A.9)
        G_nu  = C3 max(0, -dnuTilda/dn)/(|grad U| kappa y)            (A.8)
        G_omega = d|omega|/dn sqrt(nuTilda/|grad U|^3)               (A.11)
        f_R   = 1 (G <= C4), 0 (G >= 4/3 C4),
                1/(1 + exp(-6 a/(1 - a^2))), a = (7/6 C4 - G)/(C4/6)  (A.10)
        f_R   = 1 where |omega| < zeta |grad U| (limiter A.12, zeta > 0)

    with f_d(x) = 1 - tanh((C1 x)^C2) the model's first shielding function
    (DDES: f_d of r_d with Cd1, Cd2; IDDES: f_dt of r_dt with Cdt1, Cdt2,
    applied the same way: an extension of the paper, which defines the
    protection for DDES), n = grad y/|grad y| the wall normal pointing away
    from the wall (A.21), and the gradients of nuTilda, |omega| and y taken
    over the fluid with their wall values (nuTilda 0, y 0, |omega| the cell
    value, i.e. no wall contribution to its normal derivative), averaged
    over each linked group like the velocity gradient of the model.
    nuTilda enters G_omega as max(nuTilda, 0) (SA-neg).

    OpenFOAM v2412 and later have the same shielding in
    SpalartAllmarasDDES (shielding ZDES2020) with the wall normal of
    wallDist, which points into the wall for meshWave; the ibmLevelSet
    normal points away from it, hence the own normal here.

    \verbatim
    <model>Coeffs
    {
        shielding   ZDES2020;   // standard (default): the stock function
        Cd3         25;
        Cd4         0.03;
        usefP2      false;      // true: reinforced f_P2 (A.9)
        betaZDES    2.5;
        zetaZDES    0;          // > 0: limited inhibition (A.12), 0.8
    }
    \endverbatim
    Coefficients as recommended by the authors, who discourage tuning them.

\*---------------------------------------------------------------------------*/

#ifndef ibmZDESShielding_H
#define ibmZDESShielding_H

#include "volFields.H"
#include "fvc.H"
#include "Enum.H"
#include "Switch.H"
#include "dimensionedScalar.H"
#include "cutCellGeometry.H"

namespace Foam
{

class ibmZDESShielding
{
public:

    enum class mode { standard, ZDES2020 };

private:

    static const Enum<mode>& modeNames()
    {
        static const Enum<mode> names
        ({
            { mode::standard, "standard" },
            { mode::ZDES2020, "ZDES2020" },
        });
        return names;
    }

    mode mode_;
    scalar C3_;
    scalar C4_;
    Switch usefP2_;
    scalar beta_;
    scalar zeta_;

public:

    explicit ibmZDESShielding(const dictionary& dict)
    :
        mode_(modeNames().getOrDefault("shielding", dict, mode::standard)),
        C3_(25),
        C4_(0.03),
        usefP2_(false),
        beta_(2.5),
        zeta_(0)
    {
        read(dict);
    }

    void read(const dictionary& dict)
    {
        mode_ = modeNames().getOrDefault("shielding", dict, mode::standard);
        if (mode_ == mode::ZDES2020)
        {
            dict.readIfPresent("Cd3", C3_);
            dict.readIfPresent("Cd4", C4_);
            dict.readIfPresent("usefP2", usefP2_);
            dict.readIfPresent("betaZDES", beta_);
            dict.readIfPresent("zetaZDES", zeta_);
        }
    }

    bool enhanced() const { return mode_ == mode::ZDES2020; }

    void print(const word& type) const
    {
        if (enhanced())
        {
            Info<< type << ": shielding ZDES mode 2 (Deck & Renard, 2020), "
                << "Cd3 " << C3_ << ", Cd4 " << C4_ << ", usefP2 " << usefP2_
                << ", betaZDES " << beta_ << ", zetaZDES " << zeta_ << nl;
        }
    }

    //- The protection function f_P from the model's first shielding
    //  function fd = 1 - tanh((C1 r)^C2) and its argument r
    tmp<volScalarField> protection
    (
        const cutCellGeometry& ibm,
        const volScalarField& fd,
        const volScalarField& r,
        const dimensionedScalar& C1,
        const dimensionedScalar& C2,
        const volTensorField& gradU,
        const volScalarField& nuTilda,
        const volScalarField& y,
        const dimensionedScalar& kappa
    ) const
    {
        const fvMesh& mesh = y.mesh();
        const label nCells = mesh.nCells();
        const volScalarField magGradU(mag(gradU));
        const dimensionedScalar gradEps(magGradU.dimensions(), SMALL);

        // Wall normal away from the wall, from the fluid gradient of y
        volVectorField n(ibm.fluidGrad(y, scalarField(nCells, Zero)));
        ibm.groupAverage(n.primitiveFieldRef());
        n /= mag(n) + dimensionedScalar(n.dimensions(), VSMALL);

        // Second shielding: the decay of nuTilda away from the wall
        volVectorField gradNuTilda
        (
            ibm.fluidGrad(nuTilda, scalarField(nCells, Zero))
        );
        ibm.groupAverage(gradNuTilda.primitiveFieldRef());
        const volScalarField GNu
        (
            C3_
           *max
            (
                -(gradNuTilda & n),
                dimensionedScalar(nuTilda.dimensions()/dimLength, Zero)
            )
           /(max(magGradU, gradEps)*kappa*y)
        );
        volScalarField fP2(1 - tanh(pow(C1*GNu, C2)));
        if (usefP2_)
        {
            fP2 *=
                (1 - tanh(pow(C1*beta_*r, C2)))
               /max(fd, dimensionedScalar(dimless, SMALL));
        }

        // Inhibition: |omega| growing away from the wall (the bottom of a
        // detached shear layer)
        volScalarField magOmega
        (
            IOobject
            (
                "magOmega", mesh.time().timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            ::sqrt(scalar(2))*mag(skew(gradU))
        );
        // The coupled values (processor, cyclic) from the neighbour cells:
        // gradU is group-averaged on the cells only
        magOmega.correctBoundaryConditions();
        volVectorField gradMagOmega
        (
            ibm.fluidGrad(magOmega, magOmega.primitiveField())
        );
        ibm.groupAverage(gradMagOmega.primitiveFieldRef());
        const volScalarField GOmega
        (
            (gradMagOmega & n)
           *sqrt
            (
                max(nuTilda, dimensionedScalar(nuTilda.dimensions(), Zero))
               /max(pow3(magGradU), pow3(gradEps))
            )
        );
        const volScalarField a((7.0/6.0*C4_ - GOmega)/(C4_/6.0));
        volScalarField fR
        (
            pos(C4_ - GOmega)
          + 1.0/(1 + exp(min(-6*a/max(1 - sqr(a), scalar(SMALL)), scalar(50))))
           *pos(4*C4_/3.0 - GOmega)*pos(GOmega - C4_)
        );
        if (zeta_ > 0)
        {
            fR = pos(magOmega - zeta_*magGradU)*fR
               + neg(magOmega - zeta_*magGradU);
        }

        return tmp<volScalarField>::New("fP", fd*(1 - (1 - fP2)*fR));
    }
};

} // End namespace Foam

#endif
