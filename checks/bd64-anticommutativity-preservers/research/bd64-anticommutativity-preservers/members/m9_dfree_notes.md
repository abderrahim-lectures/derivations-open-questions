# The book's definition of a $d$-free subset

This reproduces Definition 3.1 of Brešar--Chebotar--Martindale, *Functional Identities* (2007), in standard left-composition notation. It is included because "4-free" is a functional-identity hypothesis, not a synonym for "noncommutative enough" or for having no polynomial identity of low degree.

Let $Q$ be a unital ring with center $C$. Fix $m\ge1$, nonempty subsets $R_1,\dots,R_m\subseteq Q$, and subsets $I,J\subseteq\{1,\dots,m\}$. Write $\vec R=R_1\times\cdots\times R_m$. For each $i\in I$ and $j\in J$, consider arbitrary maps $E_i$ and $F_j$ into $Q$, where $E_i$ depends on the $m-1$ variables $x_k$ with $k\ne i$, and $F_j$ depends on the $x_k$ with $k\ne j$. (The domains are the corresponding products of the $R_k$.) The two basic identities are
$$\sum_{i\in I}E_i(x_1,\dots,\widehat{x_i},\dots,x_m)x_i+
 \sum_{j\in J}x_jF_j(x_1,\dots,\widehat{x_j},\dots,x_m)=0, \tag{Z}$$
and the same sum lying in $C$,
$$\sum_{i\in I}E_i x_i+\sum_{j\in J}x_jF_j\in C. \tag{C}$$
Both are required for every $(x_1,\dots,x_m)\in\vec R$.

Write $\vec R_{\widehat i}$ for the product of the $R_\ell$ with $\ell\ne i$, and $\vec R_{\widehat{ij}}$ for the product with both $i,j$ omitted. A **standard solution** has maps
$$p_{ij}:\vec R_{\widehat{ij}}\to Q\quad(i\in I,j\in J,i\ne j),
 \qquad \lambda_k:\vec R_{\widehat k}\to C\quad(k\in I\cup J).$$
Thus $p_{ij}$ is independent of both $x_i,x_j$, and **$\lambda_k$ is independent of $x_k$** (it may depend on the other $m-1$ variables). With $x_i^m$ and $x_{ij}^m$ denoting the corresponding tuples with variables omitted, the standard form is
$$E_i(x_i^m)=\sum_{j\in J\setminus\{i\}}x_jp_{ij}(x_{ij}^m)+\lambda_i(x_i^m)\qquad(i\in I),$$
$$F_j(x_j^m)=-\sum_{i\in I\setminus\{j\}}p_{ij}(x_{ij}^m)x_i-\lambda_j(x_j^m)\qquad(j\in J),$$
and $\lambda_k=0$ whenever $k\notin I\cap J$. For $m=1$, maps on the empty tuple, including $E,F$ and $\lambda$, are constants; for $m=2$, each $p_{ij}$ is constant.

The tuple $(R_1,\dots,R_m)$ is a **$d$-free subset of $Q^m$** if, for all $I,J$:

* when $\max(|I|,|J|)\le d$, every instance of (Z) has only standard solutions;
* when $\max(|I|,|J|)\le d-1$, every instance of (C) has only standard solutions.

A single subset $R\subseteq Q$ is a **$d$-free subset of $Q$** if the constant tuple $(R,\dots,R)$ has this property for every $m\ge1$.

Two consequences used in the audit are:

* Corollary 3.5: if $P\subseteq R\subseteq Q$ and $P$ is $d$-free in $Q$, then $R$ is also $d$-free in $Q$. Thus a subset of a $d$-free set need not be $d$-free.
* Corollaries 2.17 and 2.22, as used in Section 7.3: $M_n(R)$ is $d$-free in itself for $d\le n$ for every unital ring $R$. In particular it is 4-free when $n\ge4$.

Source: `books/functional-identities-2007.txt`, equations (3.4)--(3.6), Definition 3.1 and Corollary 3.5 (around lines 2580--2869), and Corollary 2.22 (around line 2351).
