# 3D conformal geometric algebra
*An introduction for readers who know vectors, dot products, and the equations of planes and spheres.*

Conformal geometric algebra (CGA) lets you build a circle from three points, intersect two spheres, and move the result using the same algebra. The central idea is to **turn geometric equations into linear constraints on an embedded point**. Start with the embedding, then follow the same idea through joins, meets, and transformations. The worked guide [Sphere intersections in 3D CGA](sphere_intersections_cga.md) applies the theory to spheres and includes Python examples.

## 1. Lift a point from 3D to 5D

Start with the usual Euclidean vector $x=x_1e_1+x_2e_2+x_3e_3$. Add two directions $o$ and $n$, both orthogonal to the Euclidean directions, with

$$
o^2=n^2=0,\qquad o\cdot n=-1.
$$

Here $o$ represents the origin and $n=e_\infty$ represents infinity. A nonzero vector with square zero is called **null**. You can build the null basis from two orthogonal unit directions $e_+^2=+1$ and $e_-^2=-1$:

$$
n=e_++e_-,\qquad o=\frac{e_--e_+}{2}.
$$

There are four positive and one negative square in the orthogonal basis, so this algebra is called $\mathrm{Cl}(4,1)$. We use the Doran–Lasenby null directions with the point scale fixed by $X\cdot n=-1$. Some presentations use a different overall scale for points.

To embed $x$, try $X=o+x+\alpha n$. Its square is $X^2=|x|^2-2\alpha$, so requiring it to be null fixes $\alpha$:

$$
F(x)=o+x+\frac{|x|^2}{2}n,\qquad
F(x)^2=0,\qquad F(x)\cdot n=-1.
$$

The extra $n$ coefficient stores the quadratic term $|x|^2/2$. For example, the point $(1,2,0)$ is the full 5-vector $o+e_1+2e_2+\tfrac52 n$. If you obtain a scaled representative $Y$ of a finite point, divide it by $-Y\cdot n$ before reading off its Euclidean components. Multiplying by a nonzero scalar leaves the point unchanged. The vector $n$ is the representative for which that finite-point normalization is unavailable.

The inner product of two embedded points captures their separation:

$$
F(x)\cdot F(y)=x\cdot y-\frac{|x|^2+|y|^2}{2}
=-\frac{|x-y|^2}{2}.
$$

## 2. The three products you will use

For vectors $a,b$, the **geometric product** is $ab=a\cdot b+a\wedge b$. The dot part is symmetric and the wedge part is antisymmetric:

$$
a\cdot b=\tfrac12(ab+ba),\qquad
a\wedge b=\tfrac12(ab-ba).
$$

The wedge of independent vectors records the subspace they span, together with its orientation and a scale. For instance $e_1\wedge e_2$ records the $e_1,e_2$ plane in the vector space. The wedge of $k$ independent vectors is a **blade of grade $k$**. A **multivector** is any sum of terms from the algebra, possibly of several grades. The five-dimensional algebra has $2^5=32$ basis blades, counting the scalar $1$.

For a vector $X$ and a grade-$k$ blade $B$, the wedge $X\wedge B=\langle XB\rangle_{k+1}$ adds a direction. For $k\ge 1$, the contraction $X\cdot B=\langle XB\rangle_{k-1}$ takes the part one grade lower. The notation $\langle M\rangle_j$ means “keep only the grade-$j$ part of $M$”.

## 3. Join from points

If $B=X_1\wedge\cdots\wedge X_k$ is nonzero, then $X\wedge B=0$ exactly when $X$ lies in the vector span of its factors. In CGA we only read the **null directions** in that span as geometric points. This is how the span of three conformal points gives a circle in ordinary 3D.

| Figure | Direct blade $B$ | Grade |
|---|---|---:|
| Point pair | $X_1\wedge X_2$ | 2 |
| Line | $X_1\wedge X_2\wedge n$ | 3 |
| Circle | $X_1\wedge X_2\wedge X_3$ | 3 |
| Plane | $X_1\wedge X_2\wedge X_3\wedge n$ | 4 |
| Sphere | $X_1\wedge X_2\wedge X_3\wedge X_4$ | 4 |

Use independent generators. A proper circle needs three noncollinear points. Three distinct collinear points yield a line, whose span includes $n$. Four noncoplanar points define a sphere. Four coplanar points that lie on one circle give a zero fourfold wedge. If four coplanar points give a nonzero fourfold wedge, it represents their plane.

Think of the join as adding enough independent directions to describe a figure. Including $n$ makes the figure pass through infinity in the conformal model. A line is a generalized circle through infinity, and a plane is a generalized sphere through infinity. The wedge of two blades gives their join when their spans have no shared direction. If they share directions, take a basis of the combined span and wedge its independent vectors.

## 4. Duality and incidence

The grade-5 **pseudoscalar** is the oriented volume blade of the whole space:

$$
I=e_1e_2e_3e_+e_-,\qquad I^2=-1,\qquad I^{-1}=-I.
$$

We use the right dual $B^*=BI^{-1}$. Multiply the result by $I$ to recover $B$. In the orthogonal basis, dualizing a basis blade leaves the basis directions it was missing, with the sign determined by the ordering and metric. For example, if $B=e_1e_2e_3e_+$, then $B^*=-e_-$. The span of $B^*$ is the metric-orthogonal complement of the span of $B$.

It follows that a direct grade-4 blade for a plane or sphere has a vector dual $b$. The geometric product of two vectors has only scalar and bivector parts. In $XB=XbI$, the scalar $X\cdot b$ becomes grade 5 and the bivector part becomes grade 3. Hence

$$
X\wedge B=(X\cdot b)I,\qquad X\wedge B=0\iff X\cdot b=0.
$$

More generally, for a blade $B$ of grade 1 through 4, $(X\wedge B)I^{-1}=X\cdot B^*$. If $B^*=b_1\wedge\cdots\wedge b_m$, where the $b_j$ are independent, incidence means $X\cdot b_j=0$ for every $j$. You can store those vectors once and test their scalar equations directly.

### Read a vector dual as an equation

Write a general vector as $b=\alpha o+v+\beta n$, with $v$ Euclidean. Substituting the embedding gives one scalar constraint:

$$
F(x)\cdot b=-\frac{\alpha}{2}|x|^2+v\cdot x-\beta.
$$

| Dual | Scalar residual | What its zero set means |
|---|---|---|
| $\pi=u+hn$, with $\lvert u\rvert=1$ | $u\cdot x-h$ | Plane with unit normal $u$ and offset $h$ |
| $s=F(c)-\tfrac12r^2n$ | $\tfrac12(r^2-\lvert x-c\rvert^2)$ | Sphere of center $c$ and radius $r$ |
| $s=F(c)$ | $-\tfrac12\lvert x-c\rvert^2$ | Radius-zero sphere at $c$ |

If $\alpha=0$ and $v\ne0$, the equation is a plane and $n\cdot b=0$, so it contains conformal infinity. If $\alpha\ne0$, divide by $\alpha$ and complete the square. The center is $c=v/\alpha$, and the squared radius is $|c|^2-2\beta/\alpha$. A negative squared radius means there are no real points. The special vector proportional to $n$ gives only infinity.

A sphere dual looks like its embedded center with one extra coefficient. Moving from $F(c)$ to $F(c)-r^2n/2$ changes the target for the squared distance from zero to $r^2$. That is where the radius lives.

**Example.** For the unit circle in $z=0$, use $\pi=e_3$ and $s=o-\tfrac12n$. The two scalar residuals are $z$ and $(1-|x|^2)/2$. The entire dual bivector is $\pi\wedge s=e_3\wedge o-\tfrac12e_3\wedge n$. The direct trivector is $(\pi\wedge s)I$.

## 5. Meet by collecting constraints

A point belongs to the meet of two figures if it satisfies the constraints of both. In dual form, collect the independent constraint vectors in one blade. When the two sets are independent, the direct meet is

$$
M=(A^*\wedge B^*)I.
$$

For two spheres it is $(s_A\wedge s_B)I$, a grade-3 blade. A real circle, a single tangent point, and an empty real locus can all come from this same expression. The formula encodes a conformal subspace. The geometric answer comes from looking for real null directions in it.

If a constraint is repeated or becomes linearly dependent on the others, keep an independent basis before wedging. A zero produced by repeated factors means the wedge lost rank. For example:

- **Two coplanar circles.** Keep their common plane once and one sphere constraint per circle. For two distinct circles with independent combined constraints this gives a grade-2 direct blade, which can represent a real point pair, a tangent point, or no real point. For concentric circles with unequal radii the difference of the sphere constraints is proportional to $n$. The resulting equation $X\cdot n=0$ rules out every finite point, while the sphere constraints rule out infinity.
- **Three spheres.** Collect the three normalized sphere duals. With independent constraints, $P=(s_1\wedge s_2\wedge s_3)I$ is a direct point-pair bivector. $P^2>0$ gives two real conformal points, $P^2=0$ with $P\ne0$ gives one null direction, and $P^2<0$ gives none. A proper sphere excludes infinity, so any such null direction is finite. Swapping the order of the constraints only changes the overall sign. In code, check numerical rank and use a tolerance near tangency.
- **Line and sphere.** Combine the line's two independent plane constraints with the sphere constraint. This is the same point-pair construction.

For two normalized sphere duals, their difference $s_B-s_A$ has no $o$ component because the two $o$ coefficients were both one. If the centers differ, this produces the **radical plane**. Its equation says that the two squared-distance residuals agree. It is an ordinary plane because the $|x|^2$ terms cancel and the remaining equation is linear in $x$. Cutting either sphere with this plane gives their common circle when there is a real crossing. See the companion guide for the derivation.

## 6. Transformations

A **versor** is a geometric product of invertible vectors. For the even transformations below, a **rotor** $Q$ has $Q\widetilde Q=1$, where $\widetilde Q$ reverses the order of vector factors. Transform $X$ by $QX\widetilde Q$ and normalize if needed. The same sandwich acts on the factors of a blade, so you can move an entire sphere or circle at once.

### Translation by a Euclidean vector $t$

Since $(tn)^2=0$, $T=\exp(-tn/2)=1-tn/2$ and $\widetilde T=1+tn/2$. Expanding the sandwich on the basis pieces gives

$$
To\widetilde T=o+t+\tfrac12|t|^2n,\qquad
Tx\widetilde T=x+(t\cdot x)n,\qquad Tn\widetilde T=n.
$$

Adding the pieces yields $TF(x)\widetilde T=F(x+t)$, since $|x+t|^2/2=|x|^2/2+t\cdot x+|t|^2/2$.

### Rotation about the origin

For an oriented Euclidean plane, take its unit bivector $J$ with $J^2=-1$. Then $Q=\exp(-\theta J/2)=\cos(\theta/2)-J\sin(\theta/2)$. For example $J=e_1e_2$ gives $Qe_1\widetilde Q=e_1\cos\theta+e_2\sin\theta$. The rotor commutes with $o$ and $n$, so the sandwich rotates only the spatial part.

### Dilation about the origin

Set $H=o\wedge n$. Then $H^2=1$, $Ho=-o$, $oH=o$, $Hn=n$, and $nH=-n$. It commutes with spatial vectors. For a scale $\lambda>0$, choose $D=\exp(\tfrac12\log(\lambda)H)$. The sandwich rescales $o$ by $1/\lambda$ and $n$ by $\lambda$:

$$
DF(x)\widetilde D=\lambda^{-1}o+x+\tfrac12\lambda|x|^2n
=\lambda^{-1}F(\lambda x).
$$

Normalizing the point gives the dilation $x\mapsto\lambda x$.

### Plane reflection and spherical inversion

For a vector dual $b$ with $b^2\ne0$, the reflection is
$$
X'=-bXb^{-1}=X-2\frac{X\cdot b}{b^2}b.
$$

The second form follows from $bX+Xb=2X\cdot b$. With $b=\pi=u+hn$, the Euclidean component gives $x'=x-2(u\cdot x-h)u$. A point on the plane has zero residual, so it stays fixed.

With $b=s=o-r^2n/2$, the same operation is inversion in the radius-$r$ sphere centered at the origin. For $X=F(x)$, $X\cdot s=(r^2-|x|^2)/2$. The spatial component of $X'$ is still $x$, but its $o$ coefficient becomes $|x|^2/r^2$. Dividing by that coefficient gives $x'=r^2x/|x|^2$. The origin and infinity are exchanged. For a sphere centered at $c$, translate to the origin, invert, then translate back. Since these maps send conformal subspaces and null directions to conformal subspaces and null directions, inversion can exchange a circle and a line, or a sphere and a plane.

### Special conformal transformation

Compose unit spherical inversion, translation by $-k$, and unit inversion again, where $k$ is a Euclidean vector. After the first two steps the point has coordinates $x/|x|^2-k$. Applying the last inversion and simplifying gives

$$
x'=\frac{x-|x|^2k}{1-2k\cdot x+|k|^2|x|^2}.
$$

The composition fixes the origin and can send a finite point to infinity. The formula holds where the denominator is nonzero and extends to the compactified space by the conformal action.

## 7. A picture for the point at infinity

A null direction has a representative with its $e_-$ coefficient set to one. Its remaining four coordinates form a unit vector, giving a point of the 3-sphere $S^3$. For $x\in\mathbb R^3$, dividing $F(x)$ by its $e_-$ coefficient yields the four coordinates

$$
\left(\frac{2x}{1+|x|^2},\frac{|x|^2-1}{1+|x|^2}\right)\in S^3.
$$

As $|x|\to\infty$, this tends to the north pole $(0,0,0,1)$, the image of $n$. If you restrict the construction to a Euclidean plane with its own 2D coordinates $(u,v)$, the same formula gives inverse stereographic projection onto $S^2$, the Riemann sphere. A line lifts to a circle through the north pole. A finite circle lifts to a circle away from it.

## Glossary

| Term | Meaning here |
|---|---|
| Blade | A wedge of vectors that encodes their span and orientation. |
| Contraction | An inner-product operation that removes a grade when applied by a vector to a blade. |
| Dual | Here, multiplication by $I^{-1}$, which turns a direct blade into its orthogonal constraints. |
| Grade | Number of vector factors in a pure exterior term. |
| Homogeneous coordinates | A representation in which multiplication by any nonzero scalar preserves the geometric object. |
| Incidence | The relation “this point lies on this figure.” |
| Join / meet | Generate the combined span / collect the constraints of the intersection. |
| Null vector | A nonzero vector whose square is zero. |
| Radical plane | The plane where two spheres have equal values of $\lvert x-c_i\rvert^2-r_i^2$. |
| Rotor | An even versor used here with reverse equal to inverse. |
| Sandwich | A transformation by multiplication on both sides of an object. |

## Further reading

- Chris Doran and Anthony Lasenby, *Geometric Algebra for Physicists*, Chapter 10, especially §§10.2–10.5. [Cambridge University Press](https://www.cambridge.org/core/books/abs/geometric-algebra-for-physicists/geometry/35884F67A8812A149ABAEC01F1A0A9B7)
- Chris Doran, Anthony Lasenby, and Joan Lasenby, *Conformal Geometry, Euclidean Space and Geometric Algebra*, especially §§6–7. [arXiv](https://arxiv.org/abs/cs/0203026)
