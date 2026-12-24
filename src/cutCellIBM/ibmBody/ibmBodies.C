#include "ibmBodies.H"
#include "mathematicalConstants.H"
#include "fvMesh.H"
#include "Time.H"
#include "searchableSurface.H"
#include "triSurfaceMesh.H"
#include "triSurfaceTools.H"
#include "labelVector.H"
#include <algorithm>
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(cylinderBody, 0);
    addToRunTimeSelectionTable(ibmBody, cylinderBody, dictionary);
    defineTypeNameAndDebug(sphereBody, 0);
    addToRunTimeSelectionTable(ibmBody, sphereBody, dictionary);
    defineTypeNameAndDebug(boxBody, 0);
    addToRunTimeSelectionTable(ibmBody, boxBody, dictionary);
    defineTypeNameAndDebug(planeBody, 0);
    addToRunTimeSelectionTable(ibmBody, planeBody, dictionary);
    defineTypeNameAndDebug(searchableSurfaceBody, 0);
    addToRunTimeSelectionTable(ibmBody, searchableSurfaceBody, dictionary);
    defineTypeNameAndDebug(alphaFieldBody, 0);
    addToRunTimeSelectionTable(ibmBody, alphaFieldBody, dictionary);
}


// * * * * * * * * * * * * * * * * cylinder  * * * * * * * * * * * * * * * * //

Foam::cylinderBody::cylinderBody
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ibmBody(name, mesh, dict),
    centre_(dict.get<point>("centre")),
    axis_(normalised(dict.get<vector>("axis"))),
    radius_(dict.get<scalar>("radius"))
{}


void Foam::cylinderBody::levelSet
(
    const pointField& pts,
    scalarField& phi
) const
{
    forAll(pts, i)
    {
        const vector d(pts[i] - centre_);
        phi[i] = mag(d - (d & axis_)*axis_) - radius_;
    }
}


// * * * * * * * * * * * * * * * * * sphere  * * * * * * * * * * * * * * * * //

Foam::sphereBody::sphereBody
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ibmBody(name, mesh, dict),
    centre_(dict.get<point>("centre")),
    radius_(dict.get<scalar>("radius"))
{}


bool Foam::sphereBody::massProperties
(
    scalar& volume,
    symmTensor& inertia
) const
{
    volume = 4.0/3.0*constant::mathematical::pi*pow3(radius_);
    inertia = 0.4*sqr(radius_)*volume*symmTensor::I;
    return true;
}


void Foam::sphereBody::levelSet
(
    const pointField& pts,
    scalarField& phi
) const
{
    forAll(pts, i)
    {
        phi[i] = mag(pts[i] - centre_) - radius_;
    }
}


// * * * * * * * * * * * * * * * * * * box * * * * * * * * * * * * * * * * * //

Foam::boxBody::boxBody
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ibmBody(name, mesh, dict),
    min_(dict.get<point>("min")),
    max_(dict.get<point>("max"))
{}


bool Foam::boxBody::massProperties
(
    scalar& volume,
    symmTensor& inertia
) const
{
    const vector L(max_ - min_);
    volume = L.x()*L.y()*L.z();
    inertia = symmTensor
    (
        volume/12*(sqr(L.y()) + sqr(L.z())), 0, 0,
        volume/12*(sqr(L.x()) + sqr(L.z())), 0,
        volume/12*(sqr(L.x()) + sqr(L.y()))
    );
    return true;
}


void Foam::boxBody::levelSet
(
    const pointField& pts,
    scalarField& phi
) const
{
    // Signed distance to an axis-aligned box (negative inside)
    const point c(0.5*(min_ + max_));
    const vector h(0.5*(max_ - min_));
    forAll(pts, i)
    {
        const vector q(cmptMag(pts[i] - c) - h);
        const vector qp(max(q.x(), 0.0), max(q.y(), 0.0), max(q.z(), 0.0));
        phi[i] = mag(qp) + min(cmptMax(q), 0.0);
    }
}


// * * * * * * * * * * * * * * * * * plane * * * * * * * * * * * * * * * * * //

Foam::planeBody::planeBody
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ibmBody(name, mesh, dict),
    point_(dict.get<point>("point")),
    normal_(normalised(dict.get<vector>("normal")))
{}


void Foam::planeBody::levelSet
(
    const pointField& pts,
    scalarField& phi
) const
{
    forAll(pts, i)
    {
        phi[i] = (pts[i] - point_) & normal_;
    }
}


// * * * * * * * * * * * * * * searchableSurface * * * * * * * * * * * * * * //

Foam::searchableSurfaceBody::searchableSurfaceBody
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ibmBody(name, mesh, dict),
    surfPtr_(nullptr)
{
    // Either "surface { type ...; }" or the surface type directly as "type"
    const dictionary& sdict =
        dict.found("surface") ? dict.subDict("surface") : dict;

    surfPtr_ = searchableSurface::New
    (
        sdict.get<word>("type"),
        IOobject
        (
            name,
            mesh.time().constant(),
            "triSurface",
            mesh.time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        sdict
    );

    if (!surfPtr_().hasVolumeType())
    {
        FatalIOErrorInFunction(dict)
            << "The surface of body " << name
            << " does not provide inside/outside information. "
            << "It must be closed." << exit(FatalIOError);
    }
}


Foam::point Foam::searchableSurfaceBody::centre() const
{
    return surfPtr_().bounds().centre();
}


bool Foam::searchableSurfaceBody::smoothLevelSet() const
{
    return surfPtr_().type() != "triSurfaceMesh";
}


void Foam::searchableSurfaceBody::levelSet
(
    const pointField& pts,
    scalarField& phi
) const
{
    // A triangulated surface: nearest triangle from a bounding-volume
    // hierarchy. The octree of triSurfaceMesh splits its box in all three
    // directions and stops when the triangles get duplicated; on a surface
    // extruded along one direction (2-D cases: every triangle spans the box)
    // that leaves it a few levels deep and the search close to exhaustive
    if (isA<triSurfaceMesh>(surfPtr_()))
    {
        levelSetBvh(refCast<const triSurfaceMesh>(surfPtr_()), pts, phi);
        return;
    }

    List<pointIndexHit> info;
    surfPtr_().findNearest(pts, scalarField(pts.size(), GREAT), info);

    List<volumeType> vt;
    surfPtr_().getVolumeType(pts, vt);

    forAll(pts, i)
    {
        scalar d = info[i].hit() ? mag(info[i].hitPoint() - pts[i]) : GREAT;
        phi[i] = (vt[i] == volumeType::INSIDE) ? -d : d;
    }
}


void Foam::searchableSurfaceBody::buildBvh(const triSurface& surf) const
{
    const pointField& pts = surf.points();
    const label nTri = surf.size();

    List<boundBox> triBox(nTri);
    pointField triCtr(nTri);
    forAll(surf, i)
    {
        const triFace& f = surf[i];
        triBox[i] = boundBox(pts[f[0]], pts[f[0]]);
        triBox[i].add(pts[f[1]]);
        triBox[i].add(pts[f[2]]);
        triCtr[i] = triBox[i].centre();
    }

    bvhTri_ = identity(nTri);
    DynamicList<boundBox> boxes;
    DynamicList<label> child, start, size;

    // Nodes still to split: (node, begin, end)
    DynamicList<labelVector> pending;
    boxes.append(boundBox());
    child.append(-1); start.append(0); size.append(nTri);
    pending.append(labelVector(0, 0, nTri));

    const label leafSize = 4;

    while (pending.size())
    {
        const labelVector job(pending.remove());
        const label node = job[0];
        const label b = job[1];
        const label e = job[2];

        boundBox bb(triBox[bvhTri_[b]]);
        boundBox cb(triCtr[bvhTri_[b]], triCtr[bvhTri_[b]]);
        for (label k = b + 1; k < e; ++k)
        {
            bb.add(triBox[bvhTri_[k]]);
            cb.add(triCtr[bvhTri_[k]]);
        }
        boxes[node] = bb;
        start[node] = b;
        size[node] = e - b;

        const vector span(cb.span());
        direction dir = 0;
        if (span.y() > span[dir]) dir = 1;
        if (span.z() > span[dir]) dir = 2;

        if (e - b <= leafSize || span[dir] <= 0)
        {
            continue;
        }

        // Median split of the centres along the longest direction
        const label m = (b + e)/2;
        std::nth_element
        (
            bvhTri_.begin() + b,
            bvhTri_.begin() + m,
            bvhTri_.begin() + e,
            [&](const label i, const label j)
            {
                return triCtr[i][dir] < triCtr[j][dir]
                    || (triCtr[i][dir] == triCtr[j][dir] && i < j);
            }
        );

        child[node] = boxes.size();
        for (label s = 0; s < 2; ++s)
        {
            boxes.append(boundBox());
            child.append(-1); start.append(0); size.append(0);
        }
        pending.append(labelVector(child[node], b, m));
        pending.append(labelVector(child[node] + 1, m, e));
    }

    bvhBox_.transfer(boxes);
    bvhChild_.transfer(child);
    bvhStart_.transfer(start);
    bvhSize_.transfer(size);
}


void Foam::searchableSurfaceBody::levelSetBvh
(
    const triSurface& surf,
    const pointField& pts,
    scalarField& phi
) const
{
    if (surf.empty())
    {
        phi = GREAT;
        return;
    }
    if (bvhBox_.empty())
    {
        buildBvh(surf);
    }

    const pointField& sp = surf.points();

    // Squared distance of a point to a box
    auto boxDistSqr = [](const boundBox& bb, const point& p)
    {
        scalar d2 = 0;
        for (direction c = 0; c < 3; ++c)
        {
            const scalar d =
                max(max(bb.min()[c] - p[c], p[c] - bb.max()[c]), scalar(0));
            d2 += d*d;
        }
        return d2;
    };

    DynamicList<label> stack(64);

    forAll(pts, i)
    {
        const point& p = pts[i];
        scalar best = GREAT;
        label bestTri = -1;
        point bestPt(p);

        stack.clear();
        stack.append(0);
        while (stack.size())
        {
            const label node = stack.remove();
            if (boxDistSqr(bvhBox_[node], p) >= best)
            {
                continue;
            }
            if (bvhChild_[node] < 0)
            {
                for (label k = 0; k < bvhSize_[node]; ++k)
                {
                    const label ti = bvhTri_[bvhStart_[node] + k];
                    const pointHit h(surf[ti].nearestPoint(p, sp));
                    const scalar d2 = sqr(h.distance());
                    if (d2 < best || (d2 == best && ti < bestTri))
                    {
                        best = d2;
                        bestTri = ti;
                        bestPt = h.rawPoint();
                    }
                }
            }
            else
            {
                // The nearer child is visited first
                const label c0 = bvhChild_[node];
                const scalar d0 = boxDistSqr(bvhBox_[c0], p);
                const scalar d1 = boxDistSqr(bvhBox_[c0 + 1], p);
                if (d0 <= d1)
                {
                    stack.append(c0 + 1);
                    stack.append(c0);
                }
                else
                {
                    stack.append(c0);
                    stack.append(c0 + 1);
                }
            }
        }

        const scalar d = mag(bestPt - p);
        phi[i] =
        (
            triSurfaceTools::surfaceSide(surf, p, bestTri)
         == triSurfaceTools::INSIDE
        ) ? -d : d;
    }
}


// * * * * * * * * * * * * * * * * alphaField  * * * * * * * * * * * * * * * //

Foam::alphaFieldBody::alphaFieldBody
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ibmBody(name, mesh, dict),
    fieldName_(dict.get<word>("field")),
    solidFraction_(dict.getOrDefault<bool>("solidFraction", false)),
    moving_(dict.getOrDefault<bool>("moving", false)),
    velocity_(dict.getOrDefault<vector>("velocity", Zero)),
    velocityFieldName_(dict.getOrDefault<word>("velocityField", word::null))
{
    if (moving_)
    {
        Info<< "    body " << name_ << ": alpha field re-fetched every step, "
            << "body velocity "
            << (velocityFieldName_.size() ? "from field " + velocityFieldName_
                                          : "uniform")
            << endl;
    }
}


Foam::point Foam::alphaFieldBody::centre() const
{
    return mesh_.bounds().centre();
}


void Foam::alphaFieldBody::velocity
(
    const pointField& pts,
    vectorField& U
) const
{
    U.setSize(pts.size());
    if (velocityFieldName_.size())
    {
        const volVectorField& Ub =
            mesh_.lookupObject<volVectorField>(velocityFieldName_);
        if (pts.size() != mesh_.nCells())
        {
            FatalErrorInFunction
                << "velocityField of an alphaField body can only be evaluated"
                << " at the cell centres" << exit(FatalError);
        }
        U = Ub.primitiveField();
    }
    else
    {
        U = velocity_;
    }
}


Foam::tmp<Foam::volScalarField> Foam::alphaFieldBody::alpha() const
{
    tmp<volScalarField> talpha;

    const volScalarField* fieldPtr =
        mesh_.cfindObject<volScalarField>(fieldName_);

    if (fieldPtr)
    {
        Info<< "    body " << name_ << ": fluid fraction from registered field "
            << fieldName_ << endl;
        talpha = tmp<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    name_ + ":alpha",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                *fieldPtr
            )
        );
    }
    else
    {
        Info<< "    body " << name_ << ": reading fluid fraction from field "
            << fieldName_
            << (solidFraction_ ? " (stored as solid fraction)" : "") << endl;

        talpha = tmp<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    fieldName_,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh_
            )
        );
    }

    volScalarField& a = talpha.ref();
    if (solidFraction_)
    {
        a = 1.0 - a;
    }
    if (invert_)
    {
        a = 1.0 - a;
    }
    a = max(min(a, 1.0), 0.0);

    return talpha;
}
