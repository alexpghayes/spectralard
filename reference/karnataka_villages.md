# Household networks in 75 Karnataka villages

Household social and economic networks in 75 villages in Karnataka,
India, from the second wave of the microfinance study of Banerjee,
Chandrasekhar, Duflo, and Jackson. These are the networks used in the
semi-synthetic experiments in the paper accompanying this package.

## Usage

``` r
karnataka_villages
```

## Format

An undirected, simple `tbl_graph` from the 'tidygraph' package with
16,228 nodes (households) and 141,218 edges (household pairs).

Node data:

- village:

  Village identifier from the original survey. Villages 13 and 22 have
  no network data, so identifiers run from 1 to 77.

- hhid:

  Household identifier from the original survey.

- caste:

  Caste category of the household head.

- sub_caste:

  Sub-caste of the household head.

- ownership:

  Ownership status of the house.

- rooms:

  Number of rooms in the house.

- electricity:

  Whether the house has electricity, and its source.

- occupation:

  Primary occupation of the household head.

- respondent_sex:

  Sex of the survey respondent.

- roof:

  Roof material: the first of thatch, tile, stone, sheet, or reinforced
  concrete that applies, and otherwise "Other".

Answers of "Don't know" and "Refuse to say" are coded as `NA`.

Edge data:

- from, to:

  Node indices of the two households, with `from < to`.

- village:

  Village identifier.

- relationships:

  Number of survey questions linking the pair, from 1 to 12.

- visit_home:

  Visits the other's home.

- visited_at_home:

  Is visited at home by the other.

- socialize_nonrelative:

  Socializes with the other, a non-relative.

- socialize_relative:

  Socializes with the other, a relative.

- medical_help:

  Seeks medical help from the other.

- borrow_kerosene_rice:

  Borrows kerosene or rice from the other.

- lend_kerosene_rice:

  Lends kerosene or rice to the other.

- temple_company:

  Goes to temple, mosque or church with the other.

- borrow_money:

  Borrows money from the other.

- lend_money:

  Lends money to the other.

- seek_advice:

  Seeks advice on decisions from the other.

- give_advice:

  Gives advice to the other.

The raw survey files and the script that builds this dataset are in the
`data-raw/` directory of the package's source repository.

## Source

Banerjee, A., Chandrasekhar, A. G., Duflo, E., and Jackson, M. O.
(2013). The diffusion of microfinance. *Science*, 341(6144), 1236498.
[doi:10.1126/science.1236498](https://doi.org/10.1126/science.1236498) .
Wave 2 network and household data.

## Details

Households were asked twelve questions about their relationships, such
as whom they borrow money from. The graph is simple: it has one
undirected edge for each pair of households linked by at least one
question, and logical edge columns record which questions link them. In
the source data each relationship is recorded symmetrically: a tie
exists if either household named the other, and the direction of the
question is not recorded. The column names therefore describe the survey
question, not which household borrowed or lent.

The adjacency matrix of the graph, or of one village, has entries in
\\\\0, 1\\\\: two households are adjacent if any relationship links
them. To use only some relationship types, filter the edges first.

## Examples

``` r
library(tidygraph)
#> 
#> Attaching package: ‘tidygraph’
#> The following object is masked from ‘package:stats’:
#> 
#>     filter

karnataka_villages
#> # A tbl_graph: 16228 nodes and 141218 edges
#> #
#> # An undirected simple graph with 357 components
#> #
#> # Node Data: 16,228 × 10 (active)
#>    village  hhid caste   sub_caste        ownership rooms electricity occupation
#>      <int> <int> <fct>   <fct>            <fct>     <int> <fct>       <fct>     
#>  1       1  1001 OBC     Vokkaliga/Gowda… Rented        3 Yes, priva… Small bus…
#>  2       1  1002 General Lingayath        Owned         3 Yes, Gover… Farm labo…
#>  3       1  1003 OBC     Vokkaliga/Gowda… Rented        2 Yes, priva… Dairy/Cat…
#>  4       1  1004 OBC     Vokkaliga/Gowda… Rented        5 Yes, Gover… Farm labo…
#>  5       1  1005 OBC     Vokkaliga/Gowda… Rented        3 Yes, priva… Farm labo…
#>  6       1  1006 OBC     Vokkaliga/Gowda… Owned         2 Yes, priva… Farm labo…
#>  7       1  1007 OBC     Vokkaliga/Gowda… Owned         3 Yes, priva… Private S…
#>  8       1  1008 OBC     Vokkaliga/Gowda… Owned         4 Yes, Gover… Farm land…
#>  9       1  1009 OBC     Vokkaliga/Gowda… Owned         2 Yes, priva… Industry/…
#> 10       1  1010 OBC     Vokkaliga/Gowda… Owned         5 Yes, priva… Farm land…
#> # ℹ 16,218 more rows
#> # ℹ 2 more variables: respondent_sex <fct>, roof <fct>
#> #
#> # Edge Data: 141,218 × 16
#>    from    to village relationships visit_home visited_at_home
#>   <int> <int>   <int>         <int> <lgl>      <lgl>          
#> 1     1     2       1            11 TRUE       TRUE           
#> 2     1     3       1             1 FALSE      FALSE          
#> 3     1     5       1             3 FALSE      FALSE          
#> # ℹ 141,215 more rows
#> # ℹ 10 more variables: socialize_nonrelative <lgl>, socialize_relative <lgl>,
#> #   medical_help <lgl>, borrow_kerosene_rice <lgl>, lend_kerosene_rice <lgl>,
#> #   temple_company <lgl>, borrow_money <lgl>, lend_money <lgl>,
#> #   seek_advice <lgl>, give_advice <lgl>

# One village
village_3 <- karnataka_villages |>
  activate(nodes) |>
  filter(village == 3)
A <- igraph::as_adjacency_matrix(village_3)
dim(A)
#> [1] 377 377

# Only the financial ties in that village
money_3 <- village_3 |>
  activate(edges) |>
  filter(borrow_money | lend_money)
igraph::ecount(money_3)
#> [1] 2488
```
