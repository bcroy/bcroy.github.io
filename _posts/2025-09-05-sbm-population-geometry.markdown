---
title: "Where SBM nodes land: the population geometry of spectral embeddings"
date: 2025-09-05 12:00:00 -0400
categories: RDPGs
---

_These are standard results (see Athreya et al., 2018, and Sussman et al., 2012). I work them out here for the stochastic block model because the block-level view makes the geometry easy to see. Written August–September 2025; edited for posting in November 2026._

* [table of contents]
{:toc}

## Setup

A random dot product graph (RDPG; Young and Scheinerman, 2007) gives each node $$i$$ a latent position $$x_i \in \mathbb{R}^d$$, with edge probability $$P_{ij} = \langle x_i, x_j \rangle$$. The adjacency spectral embedding (ASE) estimates these positions from an observed adjacency matrix $$A$$: take the top $$d$$ eigenpairs $$A \approx \hat{U} \hat{\Lambda} \hat{U}^T$$ and set $$\hat{X} = \hat{U} \lvert \hat{\Lambda} \rvert^{1/2}$$. The rows of $$\hat{X}$$ estimate the latent positions, up to an orthogonal rotation.

This note asks where those positions sit for a stochastic block model (SBM; Holland et al., 1983), before any sampling noise: what the embedding of the expected adjacency matrix looks like.

An SBM with $$n$$ nodes and $$k$$ blocks has:

- a membership matrix $$Z \in \{0,1\}^{n \times k}$$, with $$Z_{ia} = 1$$ if node $$i$$ is in block $$a$$ and exactly one 1 per row;
- a symmetric block probability matrix $$B \in [0,1]^{k \times k}$$;
- block sizes $$n_1, \dots, n_k$$, collected as $$D = Z^T Z = \mathrm{diag}(n_1, \dots, n_k)$$.

The expected adjacency matrix (ignoring the zero diagonal) is

$$M = \mathbb{E}[A] = Z B Z^T.$$

**Assumption.** $$B$$ is positive semidefinite with rank $$d$$. Then $$M$$ is positive semidefinite with rank $$d$$, and the SBM is an RDPG in $$d$$ dimensions. (SBMs with indefinite $$B$$ need the generalized RDPG of Rubin-Delanchey et al., 2022.)

## Reducing the problem to a k × k matrix

Define the size-weighted block matrix and the "lifting" operator

$$S = D^{1/2} B D^{1/2} \in \mathbb{R}^{k \times k}, \qquad Q = Z D^{-1/2} \in \mathbb{R}^{n \times k}.$$

$$Q$$ has orthonormal columns, since $$Q^T Q = D^{-1/2} Z^T Z D^{-1/2} = I_k$$, and it factors $$M$$ through $$S$$:

$$Q S Q^T = Z D^{-1/2} \, D^{1/2} B D^{1/2} \, D^{-1/2} Z^T = Z B Z^T = M.$$

### Eigenpairs of M come from eigenpairs of S

If $$S v = \lambda v$$, then

$$M (Q v) = Q S Q^T Q v = Q S v = \lambda \, Q v.$$

So every eigenpair $$(\lambda, v)$$ of $$S$$ gives an eigenpair $$(\lambda, Qv)$$ of $$M$$. Because $$Q$$ has orthonormal columns, $$\langle Qv, Qw \rangle = \langle v, w \rangle$$, so orthonormal eigenvectors of $$S$$ lift to orthonormal eigenvectors of $$M$$. The nonzero eigenvalues of the $$n \times n$$ matrix $$M$$ are exactly the eigenvalues of the $$k \times k$$ matrix $$S$$.

### Lifted eigenvectors are constant within blocks

For a node $$i$$ in block $$a$$, $$(Qv)_i = v_a / \sqrt{n_a}$$. Each eigenvector of $$M$$ therefore takes a single value on every block.

A useful consequence: write $$u_j = Q v_j$$ and let $$u_j^{(a)}$$ be its restriction to the nodes in block $$a$$. Then

$$\langle u_j^{(a)}, u_l^{(a)} \rangle = n_a \cdot \frac{(v_j)_a}{\sqrt{n_a}} \cdot \frac{(v_l)_a}{\sqrt{n_a}} = (v_j)_a \, (v_l)_a.$$

In particular, $$\lVert u_j^{(a)} \rVert^2 = (v_j)_a^2$$: the share of eigenvector $$j$$'s mass that falls in block $$a$$ is read directly off the small eigenvector $$v_j$$.

## Block centers

Let $$S = V \Lambda V^T$$ with the $$d$$ nonzero eigenvalues in $$\Lambda$$ and orthonormal $$V \in \mathbb{R}^{k \times d}$$. The population embedding is $$X = (QV) \Lambda^{1/2}$$. Define the $$k \times d$$ matrix of block centers

$$\nu = D^{-1/2} V \Lambda^{1/2}.$$

Then $$X = Q V \Lambda^{1/2} = Z D^{-1/2} V \Lambda^{1/2} = Z \nu$$: every node in block $$a$$ sits exactly at $$\nu_a$$, the $$a$$th row of $$\nu$$.

### The centers encode B

$$\nu \nu^T = D^{-1/2} V \Lambda V^T D^{-1/2} = D^{-1/2} S D^{-1/2} = B.$$

So for all blocks $$a, b$$:

$$\langle \nu_a, \nu_b \rangle = B_{ab}, \qquad \lVert \nu_a \rVert^2 = B_{aa}, \qquad \lVert \nu_a - \nu_b \rVert^2 = B_{aa} + B_{bb} - 2 B_{ab}.$$

The radius of each block center is the square root of its within-block edge probability, and the distance between two centers depends only on the within- and between-block probabilities. These identities are invariant to the rotation ambiguity in $$\nu$$.

Two points are easy to miss:

1. **Block sizes do not move the centers.** Since $$\nu \nu^T = B$$, the centers are determined by $$B$$ alone, up to rotation. Block sizes change the eigenvalues of $$S$$, and so the order in which eigenvectors appear and the spread of nodes around the centers once there is sampling noise. They do not change where the centers are.
2. **The identities need $$d = \mathrm{rank}(B)$$.** If the embedding keeps fewer dimensions than the rank of $$B$$, then $$\nu \nu^T \neq B$$, and the inner products no longer recover the block probabilities.

## Example: two blocks

Take $$B = \begin{pmatrix} p & q \\ q & p \end{pmatrix}$$ with $$p > q \geq 0$$, so $$B$$ is positive definite with eigenvalues $$p + q$$ and $$p - q$$. One valid choice of centers is

$$\nu_1 = \left( \sqrt{\tfrac{p+q}{2}}, \ \sqrt{\tfrac{p-q}{2}} \right), \qquad \nu_2 = \left( \sqrt{\tfrac{p+q}{2}}, \ -\sqrt{\tfrac{p-q}{2}} \right).$$

Both centers have squared norm $$p$$, their inner product is $$q$$, and their squared distance is $$2(p - q)$$. The blocks share a common component along the first axis, which reflects overall density, and separate along the second, by an amount set by the gap between within- and between-block connectivity. This is the same for any block sizes $$n_1, n_2$$.

## What this leaves open

With sampling noise, each embedded node scatters around its block center. How far it scatters, and how that spread depends on block sizes, determines how well the blocks can be told apart. Athreya et al. (2018) give a central limit theorem for individual nodes; working out what it implies at the level of blocks is the natural next step.

## References

- Athreya, A., Fishkind, D. E., Tang, M., Priebe, C. E., Park, Y., Vogelstein, J. T., Levin, K., Lyzinski, V., Qin, Y., and Sussman, D. L. (2018). [Statistical inference on random dot product graphs: a survey](https://jmlr.org/papers/v18/17-448.html). *Journal of Machine Learning Research*, 18(226).
- Holland, P. W., Laskey, K. B., and Leinhardt, S. (1983). Stochastic blockmodels: First steps. *Social Networks*, 5(2).
- Rubin-Delanchey, P., Cape, J., Tang, M., and Priebe, C. E. (2022). A statistical interpretation of spectral embedding: the generalised random dot product graph. *Journal of the Royal Statistical Society, Series B*, 84(4).
- Sussman, D. L., Tang, M., Fishkind, D. E., and Priebe, C. E. (2012). A consistent adjacency spectral embedding for stochastic blockmodel graphs. *Journal of the American Statistical Association*, 107(499).
- Young, S. J. and Scheinerman, E. R. (2007). Random dot product graph models for social networks. *Algorithms and Models for the Web-Graph (WAW 2007)*.
