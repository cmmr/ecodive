# Root a phylogenetic tree at its midpoint

Puts the root halfway along the longest path between two tips (the
tree's diameter), so that the two most distant tips are equally far from
it (midpoint rooting, Farris 1972). This is how QIIME 2 roots the trees
that FastTree, IQ-TREE and RAxML write, which are unrooted.

## Usage

``` r
root_midpoint(tree, edge_labels = FALSE)
```

## Arguments

- tree:

  A `phylo` object with branch lengths, as from
  [`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md).
  Rooted or unrooted; its root need not be node `Ntip + 1`. Not a
  phyloseq or rbiom object: replace the tree inside one yourself.

- edge_labels:

  How to treat node labels (`tree$node.label`). `FALSE` (the default)
  keeps each label with its node, as QIIME 2 and
  `ape::root(edgelabel = FALSE)` do. `TRUE` treats each label as
  belonging to the branch above its node, as support values do, and
  moves it with that branch when the branch changes direction, as
  `phangorn::midpoint(node.labels = "support")` does. See **Node
  labels**.

## Value

A `phylo` object: the same tips and the same distances between them,
rooted at the midpoint, in `'cladewise'` order. `node.label` is kept
when the input has one.

## Details

**Why root a tree?** Several of ecodive's functions treat node
`Ntip + 1` as the root, and their results depend on where it is. A
Newick file from FastTree, IQ-TREE or RAxML starts at a node with three
children (a "basal trichotomy"), which only marks where the file starts.
Root such a tree first, e.g. `tree <- root_midpoint(read_tree(file))`.

|  |  |
|----|----|
| Function | Depends on the root? |
| [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md) | yes: each taxon's path up to the root is counted |
| [`unweighted_unifrac()`](https://cmmr.github.io/ecodive/reference/unweighted_unifrac.md), [`normalized_unifrac()`](https://cmmr.github.io/ecodive/reference/normalized_unifrac.md), [`generalized_unifrac()`](https://cmmr.github.io/ecodive/reference/generalized_unifrac.md), [`variance_adjusted_unifrac()`](https://cmmr.github.io/ecodive/reference/variance_adjusted_unifrac.md) | yes |
| [`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md) | no (a branch's weight is the same seen from either end) |
| [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md), [`philr_distance()`](https://cmmr.github.io/ecodive/reference/philr_distance.md) | yes: each balance contrasts a node's two child clades |
| [`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md) | yes: rooting decides which tip sets are clades |
| [`dpcoa()`](https://cmmr.github.io/ecodive/reference/dpcoa.md), [`mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md), [`mntd()`](https://cmmr.github.io/ecodive/reference/mpd.md), [`weighted_mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md), [`weighted_mntd()`](https://cmmr.github.io/ecodive/reference/mpd.md), [`mpd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md), [`mntd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md), [`beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md), [`beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md), [`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md) | no: they use distances along the tree |

The root-dependent functions above warn when the root has three or more
children and isn't at the tree's midpoint (to a relative tolerance of
1e-8), which is how an unrooted tree looks.

**The method.** It ports scikit-bio's `TreeNode.root_at_midpoint()`, as
QIIME 2 calls it (`reset = True`):

1.  A rooted tree is first unrooted: a root with two children is merged
    with one of them, and the two branches become one.

2.  The diameter and its two end tips are found.

3.  From the end tip farther from their common ancestor, the climb goes
    up branch by branch until half the diameter is reached. If it is
    reached exactly at a node, that node becomes the root; otherwise a
    new root node is inserted on the branch.

4.  The branches between the new and the old root change direction,
    keeping their lengths.

Tips keep their numbers and labels; the root is node `Ntip + 1`, and the
other nodes are numbered in preorder, as
[`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md)
and ape number them. Distances between tips don't change.

**Ties.** When several tip pairs share the longest distance, the pair
chosen, and so the root, follows the order of the children in the tree
(the order in the Newick text), as in scikit-bio: among equally long
paths down from a node, the first child's wins. Zero-length branches are
climbed through, so when the midpoint falls on several nodes joined by
zero-length branches, the lowest on the climbing side becomes the root.

**A root with three children.** When the midpoint is an existing node,
that node keeps all its neighbours as children, so the root can have
three or more
([`ape::is.rooted()`](https://rdrr.io/pkg/ape/man/root.html) then says
`FALSE`, as with scikit-bio's result). ecodive's functions use it as the
root all the same, and don't warn about it, because it is at the
midpoint. [`ape::multi2di()`](https://rdrr.io/pkg/ape/man/multi2di.html)
adds a zero-length branch if a two-child root is needed.

**The assumption.** Midpoint rooting assumes that evolution ran at
roughly equal rates along all lineages. 16S trees only approximate this;
Hess & De Moraes Russo (2007) tested how often it finds the root that an
outgroup gives. It needs no outgroup, which is why pipelines use it.

**Node labels.** Trees from FastTree and IQ-TREE often hold support
values as node labels. A support value belongs to a branch, not to a
node (Czech et al. 2017), so with the default `edge_labels = FALSE` the
supports on the path between the old and the new root end up on the
wrong side of their branches. Use `edge_labels = TRUE` for support
values: each label then moves with its branch. With
`edge_labels = FALSE`, an inserted root is labelled `""`; with `TRUE`,
both parts of the branch the root splits keep the branch's label, the
root's label is `""`, and the label of a branch that merges the old
root's two branches comes from the child that isn't merged into the
root. Branches above tips have no labels.

**Differences from scikit-bio.**

- A two-tip tree keeps both tips, rooted halfway between them
  (scikit-bio's `unroot()` drops one).

- A tree whose tip-to-tip distances are all 0 is an error, rather than
  returned unchanged and unrooted.

- A root with one child is dropped with its branch, which lies on no
  path between tips (scikit-bio leaves it as an unnamed tip).

- The result is numbered as ape numbers trees, and has no root edge.

- With `edge_labels = TRUE` (scikit-bio's `branch_attrs = ["name"]`),
  tips' labels never move to internal nodes.

Negative branch lengths are allowed, as in scikit-bio, though the
midpoint of a tree with them may not mean much.

**Same names in other packages.** `phangorn::midpoint()`,
`phytools::midpoint.root()` and `castor::root_at_midpoint()` do the
same; [`ape::root()`](https://rdrr.io/pkg/ape/man/root.html) roots on an
outgroup or a node. None is masked.

## References

Farris, J. S. (1972). Estimating phylogenetic trees from distance
matrices. *American Naturalist*, 106(951), 645-668.
[doi:10.1086/282802](https://doi.org/10.1086/282802)

Hess, P. N., & De Moraes Russo, C. A. (2007). An empirical test of the
midpoint rooting method. *Biological Journal of the Linnean Society*,
92(4), 669-674.
[doi:10.1111/j.1095-8312.2007.00864.x](https://doi.org/10.1111/j.1095-8312.2007.00864.x)

Czech, L., Huerta-Cepas, J., & Stamatakis, A. (2017). A critical review
on the use of support values in tree viewers and bioinformatics
toolkits. *Molecular Biology and Evolution*, 34(6), 1535-1542.
[doi:10.1093/molbev/msx055](https://doi.org/10.1093/molbev/msx055)

## See also

[`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md)

## Examples

``` r
    tree <- root_midpoint(ex_tree)
    faith(ex_counts, tree = tree)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 

    # An unrooted tree, as FastTree writes them.
    tree <- read_tree("((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;")
    tree <- root_midpoint(tree)
    tree$edge
#>      [,1] [,2]
#> [1,]    6    7
#> [2,]    7    3
#> [3,]    7    4
#> [4,]    6    8
#> [5,]    8    9
#> [6,]    9    1
#> [7,]    9    2
#> [8,]    8    5
    tree$edge.length
#> [1] 2 3 4 3 2 1 1 1
```
