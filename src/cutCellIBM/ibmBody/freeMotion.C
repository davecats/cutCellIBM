#include "freeMotion.H"
#include "addToRunTimeSelectionTable.H"

namespace
{
    // Normalised quaternion: Foam::normalised since v2112, Foam::normalize in v2106 (q/|q|, the
    // same for the unit quaternions of rotations)
    inline Foam::quaternion unitQuaternion(const Foam::quaternion& q)
    {
        #if (OPENFOAM >= 2112)
        return Foam::normalised(q);
        #else
        return Foam::normalize(q);
        #endif
    }
}

namespace Foam
{
    defineTypeNameAndDebug(freeMotion, 0);
    addToRunTimeSelectionTable(bodyMotion, freeMotion, dictionary);
}

const Foam::Enum<Foam::freeMotion::couplingType>
Foam::freeMotion::couplingNames
({
    { couplingType::EXPLICIT, "explicit" },
    { couplingType::IMPLICIT, "implicit" },
});


namespace
{
    // A direction mask: every component 0 or 1
    Foam::vector readMask
    (
        const Foam::dictionary& dict,
        const Foam::word& key,
        const Foam::vector& def
    )
    {
        const Foam::vector m(dict.getOrDefault<Foam::vector>(key, def));
        for (Foam::direction i = 0; i < Foam::vector::nComponents; ++i)
        {
            if (m[i] != 0 && m[i] != 1)
            {
                FatalIOErrorInFunction(dict)
                    << key << " " << m << ": the components must be 0 or 1"
                    << Foam::exit(Foam::FatalIOError);
            }
        }
        return m;
    }
}


Foam::freeMotion::freeMotion(const dictionary& dict)
:
    bodyMotion(dict),
    density_(dict.get<scalar>("density")),
    translationMask_(readMask(dict, "translation", vector::one)),
    rotationMask_(readMask(dict, "rotation", Zero)),
    coupling_
    (
        couplingNames.getOrDefault("coupling", dict, couplingType::IMPLICIT)
    ),
    addedMass_(dict.getOrDefault<scalar>("addedMass", 0.5)),
    volume_(dict.getOrDefault<scalar>("volume", -1)),
    inertia_(Zero),
    hasInertia_(dict.found("inertia") || dict.found("inertiaTensor")),
    gravity_(dict.getOrDefault<vector>("gravity", Zero)),
    externalForce_(dict.getOrDefault<vector>("externalForce", Zero)),
    meanPressureGradient_
    (
        dict.getOrDefault<bool>("meanPressureGradient", true)
    ),
    displacement_(Zero),
    velocity_(dict.getOrDefault<vector>("velocity", Zero)),
    orientation_(quaternion::I),
    displacement0_(Zero),
    velocity0_(velocity_),
    omega0_(Zero),
    orientation0_(quaternion::I),
    backward_(false),
    velocity00_(velocity_),
    omega00_(Zero),
    orientation00_(quaternion::I),
    dInc0_(Zero),
    thetaInc0_(Zero),
    dt0_(0),
    dtLast_(0),
    residual_(0),
    ma_(Zero),
    Ia_(Zero),
    hasPrevious_(false),
    Uprev_(Zero),
    Fprev_(Zero),
    Oprev_(Zero),
    Mprev_(Zero)
{
    if (dict.found("inertia") && dict.found("inertiaTensor"))
    {
        FatalIOErrorInFunction(dict)
            << "give either inertia (isotropic) or inertiaTensor"
            << exit(FatalIOError);
    }
    if (dict.found("inertia"))
    {
        inertia_ = dict.get<scalar>("inertia")*symmTensor::I;
    }
    else if (dict.found("inertiaTensor"))
    {
        inertia_ = dict.get<symmTensor>("inertiaTensor");
    }
    if (invariant_)
    {
        FatalIOErrorInFunction(dict)
            << "a free motion cannot be declared invariant (the body "
            << "translates)" << exit(FatalIOError);
    }
    if (density_ < 0 || addedMass_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "density and addedMass must not be negative"
            << exit(FatalIOError);
    }
    if (coupling_ == EXPLICIT && density_ == 0)
    {
        FatalIOErrorInFunction(dict)
            << "explicit coupling needs a body mass (density > 0)"
            << exit(FatalIOError);
    }
    if (coupling_ == IMPLICIT && density_ == 0 && addedMass_ == 0)
    {
        FatalIOErrorInFunction(dict)
            << "a massless body needs addedMass > 0" << exit(FatalIOError);
    }
    // The initial angular velocity about the free axes only
    omega_ = cmptMultiply(omega_, rotationMask_);
    omega0_ = omega_;
    omega00_ = omega_;
}


namespace
{
    //- Rotation vector (axis times angle, |angle| <= pi) of a unit
    //  quaternion
    Foam::vector rotationVector(const Foam::quaternion& q)
    {
        using namespace Foam;
        const scalar sgn = (q.w() < 0) ? -1 : 1;
        const vector v(sgn*q.v());
        const scalar s = mag(v);
        if (s < VSMALL) return Zero;
        return (2*Foam::atan2(s, sgn*q.w())/s)*v;
    }
}


Foam::vector Foam::freeMotion::displacement(const scalar) const
{
    return displacement_;
}


Foam::vector Foam::freeMotion::velocity(const scalar) const
{
    return velocity_;
}


Foam::tensor Foam::freeMotion::globalInertia(const quaternion& q) const
{
    const tensor R(q.R());
    return density_*(R & tensor(inertia_) & R.T());
}


void Foam::freeMotion::setMassProperties
(
    const scalar volume,
    const symmTensor& inertia
)
{
    if (volume_ <= 0)
    {
        volume_ = volume;
    }
    if (!hasInertia_ && volume > 0)
    {
        // the body's radii of gyration with the volume in use
        inertia_ = inertia/volume*volume_;
    }
    if (volume_ <= 0)
    {
        FatalIOErrorInFunction(dict_)
            << "the body gives no volume: set volume (and inertia if it "
            << "rotates) in the motion dictionary" << exit(FatalIOError);
    }
    if (rotates())
    {
        // Positive about every free axis, at any orientation: positive
        // definite
        const vector ev(eigenValues(inertia_));
        if (cmptMin(ev) <= 0)
        {
            FatalIOErrorInFunction(dict_)
                << "the body gives no moment of inertia, or one that is not "
                << "positive definite (" << inertia_ << "): set inertia or "
                << "inertiaTensor in the motion dictionary"
                << exit(FatalIOError);
        }
    }
}


void Foam::freeMotion::readState(const dictionary& dict)
{
    displacement_ = dict.get<vector>("displacement");
    velocity_ = dict.get<vector>("velocity");
    omega_ = dict.get<vector>("angularVelocity");
    if (dict.found("orientation"))
    {
        orientation_ = dict.get<quaternion>("orientation");
    }
    else
    {
        // A state of the single-axis implementation
        const scalar angle = dict.get<scalar>("angle");
        if (cmptSum(rotationMask_) != 1 && angle != 0)
        {
            FatalIOErrorInFunction(dict)
                << "a state with an angle needs exactly one free rotation "
                << "axis" << exit(FatalIOError);
        }
        orientation_ =
            (angle != 0) ? quaternion(rotationMask_, angle) : quaternion::I;
    }
    displacement0_ = displacement_;
    velocity0_ = velocity_;
    orientation0_ = orientation_;
    omega0_ = omega_;
    // The previous level (backward): the next step continues with BDF2
    if (dict.found("previous"))
    {
        const dictionary& prev = dict.subDict("previous");
        displacement0_ = prev.get<vector>("displacement");
        velocity0_ = prev.get<vector>("velocity");
        orientation0_ = prev.get<quaternion>("orientation");
        omega0_ = prev.get<vector>("angularVelocity");
        dtLast_ = prev.get<scalar>("deltaT");
    }
}


Foam::dictionary Foam::freeMotion::state() const
{
    dictionary d;
    d.add("displacement", displacement_);
    d.add("velocity", velocity_);
    d.add("orientation", orientation_);
    d.add("angularVelocity", omega_);
    if (dtLast_ > 0)
    {
        dictionary prev;
        prev.add("displacement", displacement0_);
        prev.add("velocity", velocity0_);
        prev.add("orientation", orientation0_);
        prev.add("angularVelocity", omega0_);
        prev.add("deltaT", dtLast_);
        d.add("previous", prev);
    }
    return d;
}


void Foam::freeMotion::advance
(
    const scalar dt,
    const vector& F,
    const vector& M
)
{
    const scalar m = mass();
    const vector Uk(velocity_);
    const vector Ok(omega_);

    // Time-scheme coefficients: implicit Euler (1, 1, 0) or backward
    scalar c = 1, c0 = 1, c00 = 0;
    if (backward_ && dt0_ > 0)
    {
        c00 = dt*dt/(dt0_*(dt + dt0_));
        c = 1 + dt/(dt + dt0_);
        c0 = c + c00;
    }

    // Inertia of the body in the global frame at the old orientation and at
    // the current iterate of the new one, and the unscaled one (fluid
    // density) for the bound of the added inertia
    const tensor I0(globalInertia(orientation0_));
    const tensor I1(globalInertia(orientation_));
    const tensor R1(orientation_.R());
    const tensor J1(R1 & tensor(inertia_) & R1.T());

    if (implicit())
    {
        // Bounds of the effective added mass: the given coefficient, and a
        // cap against a secant from two nearly equal iterates
        // (backward: the added mass enters as c m_a)
        const scalar maMin = c*addedMass_*volume_;
        // Secant estimate of -dt dF/dU. The estimate in use decays by the
        // factor DECAY per update and is raised at once by a larger secant:
        // the loads of an iterate carry the noise of an unconverged flow and
        // jump where cells change their status (the geometry moves with the
        // velocity), and an estimate below the true one is what makes the
        // iteration overshoot (one above it only slows it down). Secants
        // from velocity differences below SECANT of the velocity scale are
        // noise and not taken; without them the estimate keeps decaying, so
        // that a large one cannot freeze the body. Capped at CAP (m + m_min).
        static const scalar DECAY = 0.8;
        static const scalar SECANT = 1e-4;
        static const scalar CAP = 1e3;
        const scalar k2 = tr(inertia_)/3/volume_;
        const scalar Uscale = max(mag(Uk), Foam::sqrt(k2)*mag(Ok));
        forAll(translationMask_, i)
        {
            if (translationMask_[i] == 0) continue;
            scalar ma = max(DECAY*ma_[i], maMin);
            const scalar dU = Uk[i] - Uprev_[i];
            if (hasPrevious_ && mag(dU) > SECANT*max(Uscale, VSMALL))
            {
                const scalar est = -dt*(F[i] - Fprev_[i])/dU;
                ma = max(ma, min(est, CAP*(m + maMin)));
            }
            ma_[i] = ma;
        }
        // The same per free rotational direction (global axes), with the
        // diagonal of the inertia
        forAll(rotationMask_, i)
        {
            if (rotationMask_[i] == 0) continue;
            const scalar IaMin = c*addedMass_*J1(i, i);
            scalar Ia = max(DECAY*Ia_[i], IaMin);
            // noise threshold on the velocity scale of the body, as for the
            // translation (changes of the wall velocity k dw below SECANT
            // Uscale); |omega| alone is tiny when the body starts to turn
            const scalar dw = Ok[i] - Oprev_[i];
            if
            (
                hasPrevious_
             && Foam::sqrt(k2)*mag(dw) > SECANT*max(Uscale, VSMALL)
            )
            {
                const scalar est = -dt*(M[i] - Mprev_[i])/dw;
                Ia = max(Ia, min(est, CAP*(I1(i, i) + IaMin)));
            }
            Ia_[i] = Ia;
        }
        Uprev_ = Uk;
        Fprev_ = F;
        Oprev_ = Ok;
        Mprev_ = M;
        hasPrevious_ = true;
    }

    // Translation, in the free directions: (m + m_a) U^{k+1} = m U^n +
    // m_a U^k + dt F (explicit: m_a = 0); the others keep their value
    forAll(translationMask_, i)
    {
        if (translationMask_[i] > 0)
        {
            const scalar ma = implicit() ? ma_[i] : 0;
            velocity_[i] =
                (
                    m*(c0*velocity0_[i] - c00*velocity00_[i])
                  + ma*Uk[i] + dt*F[i]
                )/(c*m + ma);
        }
    }
    displacement_ = displacement0_ + (c00*dInc0_ + dt*velocity_)/c;

    // Rotation about the free axes, the same scheme for the angular
    // momentum: (I^{n+1} + I_a) omega^{k+1} = I^n omega^n + I_a omega^k + dt M
    // with the components about the fixed axes zero (the system restricted
    // to the free ones). I^{n+1} = I(q^{n+1}) depends on the new orientation
    // q^{n+1} = q(omega^{n+1} dt) q^n: the two are iterated to consistency
    // (one pass for an isotropic body), so that I^n omega^n of the next step
    // is the angular momentum and a torque-free body conserves it (the
    // gyroscopic term is the change of I with the orientation)
    if (rotates())
    {
        const vector Ia(implicit() ? Ia_ : vector::zero);
        vector b(c0*(I0 & omega0_) + dt*M);
        if (c00 > 0)
        {
            b -= c00*(globalInertia(orientation00_) & omega00_);
        }
        for (direction i = 0; i < 3; ++i)
        {
            b[i] = (rotationMask_[i] > 0) ? b[i] + Ia[i]*Ok[i] : 0;
        }

        static const label NITER = 100;
        static const scalar TOL = 1e-13;
        quaternion q(orientation_);
        vector w(Ok);
        scalar change = GREAT;
        // Every pass solves with the inertia at the orientation of the
        // previous one; converged when the angular velocity repeats
        for (label iter = 0; iter < NITER && change > 0; ++iter)
        {
            tensor A(c*globalInertia(q));
            label nFree = 0;
            direction iFree = 0;
            for (direction i = 0; i < 3; ++i)
            {
                A(i, i) += Ia[i];
                if (rotationMask_[i] > 0)
                {
                    ++nFree;
                    iFree = i;
                    continue;
                }
                for (direction j = 0; j < 3; ++j)
                {
                    A(i, j) = (i == j ? 1 : 0);
                    A(j, i) = (i == j ? 1 : 0);
                }
            }
            vector wNew(Zero);
            if (nFree == 1)
            {
                // One free axis: a scalar equation
                wNew[iFree] = b[iFree]/A(iFree, iFree);
            }
            else
            {
                wNew = inv(A) & b;
            }
            const scalar dw = mag(wNew - w);
            w = wNew;
            const scalar mw = mag(w);
            if (c00 > 0)
            {
                // the rotation of the step, backward
                const vector theta((c00*thetaInc0_ + dt*w)/c);
                const scalar mt = mag(theta);
                q =
                    (mt > 0)
                  ? unitQuaternion(quaternion(theta/mt, mt)*orientation0_)
                  : orientation0_;
            }
            else
            {
                q =
                    (mw > 0)
                  ? unitQuaternion(quaternion(w/mw, dt*mw)*orientation0_)
                  : orientation0_;
            }
            // (the first pass solved with the orientation of the iterate,
            // not the one of this omega)
            change = (iter > 0 && dw <= TOL*max(mw, VSMALL)) ? 0 : max(dw, SMALL);
        }
        if (change > 0)
        {
            WarningInFunction
                << "angular velocity and orientation not consistent after "
                << NITER << " iterations (change " << change << ")" << endl;
        }
        omega_ = w;
        orientation_ = q;
    }

    // Change of the iterate against the velocity scale of the body
    const scalar k =
        (volume_ > 0 ? Foam::sqrt(max(tr(inertia_)/3, 0)/volume_) : 0);
    const scalar dU = max(mag(velocity_ - Uk), k*mag(omega_ - Ok));
    const scalar Uref = max(max(mag(velocity_), k*mag(omega_)), VSMALL);
    residual_ = dU/Uref;
}


void Foam::freeMotion::predict
(
    const scalar dt,
    const vector& F,
    const vector& M
)
{
    // The level two steps back and the increments of the last step
    if (dtLast_ > 0)
    {
        velocity00_ = velocity0_;
        omega00_ = omega0_;
        orientation00_ = orientation0_;
        dInc0_ = displacement_ - displacement0_;
        thetaInc0_ = rotationVector(orientation_*conjugate(orientation0_));
    }
    dt0_ = dtLast_;
    dtLast_ = dt;
    displacement0_ = displacement_;
    velocity0_ = velocity_;
    omega0_ = omega_;
    orientation0_ = orientation_;
    // the secant pairs belong to one time step; the added mass is kept
    hasPrevious_ = false;
    advance(dt, F, M);
}


void Foam::freeMotion::correct
(
    const scalar dt,
    const vector& F,
    const vector& M
)
{
    advance(dt, F, M);
}
