#' Household networks in 75 Karnataka villages
#'
#' Household social and economic networks in 75 villages in Karnataka, India,
#' from the second wave of the microfinance study of Banerjee, Chandrasekhar,
#' Duflo, and Jackson. These are the networks used in the semi-synthetic
#' experiments in the paper accompanying this package.
#'
#' Households were asked twelve questions about their relationships, such as
#' whom they borrow money from. The graph is simple: it has one undirected
#' edge for each pair of households linked by at least one question, and
#' logical edge columns record which questions link them. In the source data
#' each relationship is recorded symmetrically: a tie exists if either
#' household named the other, and the direction of the question is not
#' recorded. The column names therefore describe the survey question, not
#' which household borrowed or lent.
#'
#' The adjacency matrix of the graph, or of one village, has entries in
#' \eqn{\{0, 1\}}: two households are adjacent if any relationship links
#' them. To use only some relationship types, filter the edges first.
#'
#' @format An undirected, simple `tbl_graph` from the 'tidygraph' package
#'   with 16,228 nodes (households) and 141,218 edges (household pairs).
#'
#'   Node data:
#'   \describe{
#'     \item{village}{Village identifier from the original survey. Villages 13
#'       and 22 have no network data, so identifiers run from 1 to 77.}
#'     \item{hhid}{Household identifier from the original survey.}
#'     \item{caste}{Caste category of the household head.}
#'     \item{sub_caste}{Sub-caste of the household head.}
#'     \item{ownership}{Ownership status of the house.}
#'     \item{rooms}{Number of rooms in the house.}
#'     \item{electricity}{Whether the house has electricity, and its source.}
#'     \item{occupation}{Primary occupation of the household head.}
#'     \item{respondent_sex}{Sex of the survey respondent.}
#'     \item{roof}{Roof material: the first of thatch, tile, stone, sheet, or
#'       reinforced concrete that applies, and otherwise "Other".}
#'   }
#'   Answers of "Don't know" and "Refuse to say" are coded as `NA`.
#'
#'   Edge data:
#'   \describe{
#'     \item{from, to}{Node indices of the two households, with `from < to`.}
#'     \item{village}{Village identifier.}
#'     \item{relationships}{Number of survey questions linking the pair, from
#'       1 to 12.}
#'     \item{visit_home}{Visits the other's home.}
#'     \item{visited_at_home}{Is visited at home by the other.}
#'     \item{socialize_nonrelative}{Socializes with the other, a non-relative.}
#'     \item{socialize_relative}{Socializes with the other, a relative.}
#'     \item{medical_help}{Seeks medical help from the other.}
#'     \item{borrow_kerosene_rice}{Borrows kerosene or rice from the other.}
#'     \item{lend_kerosene_rice}{Lends kerosene or rice to the other.}
#'     \item{temple_company}{Goes to temple, mosque or church with the other.}
#'     \item{borrow_money}{Borrows money from the other.}
#'     \item{lend_money}{Lends money to the other.}
#'     \item{seek_advice}{Seeks advice on decisions from the other.}
#'     \item{give_advice}{Gives advice to the other.}
#'   }
#'
#' The raw survey files and the script that builds this dataset are in the
#' `data-raw/` directory of the package's source repository.
#'
#' @source Banerjee, A., Chandrasekhar, A. G., Duflo, E., and Jackson, M. O.
#'   (2013). The diffusion of microfinance. *Science*, 341(6144), 1236498.
#'   \doi{10.1126/science.1236498}. Wave 2 network and household data.
#'
#' @examplesIf requireNamespace("tidygraph", quietly = TRUE)
#' library(tidygraph)
#'
#' karnataka_villages
#'
#' # One village
#' village_3 <- karnataka_villages |>
#'   activate(nodes) |>
#'   filter(village == 3)
#' A <- igraph::as_adjacency_matrix(village_3)
#' dim(A)
#'
#' # Only the financial ties in that village
#' money_3 <- village_3 |>
#'   activate(edges) |>
#'   filter(borrow_money | lend_money)
#' igraph::ecount(money_3)
"karnataka_villages"
