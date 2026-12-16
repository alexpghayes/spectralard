"""Parallel exhaustive seedless alignment using graspologic's existing solver.

Every one of the original 2**d sign initializations is retained. We only
parallelize those independent starts; optimal transport, Procrustes updates,
size correction, and the final distribution test remain library operations.
"""

import site
from pathlib import Path

import numpy as np
from graspologic.align import SeedlessProcrustes
from graspologic.inference import latent_distribution_test
from joblib import Parallel, delayed, parallel_config
from sklearn.utils.validation import check_array
from threadpoolctl import threadpool_limits


def _signs(index, dimension):
    # Same enumeration as graspologic: the first coordinate is the high bit.
    bits = (index >> np.arange(dimension - 1, -1, -1)) & 1
    return np.diag(1.0 - 2.0 * bits)


def _fit_start(index, X, Y, options):
    fit = SeedlessProcrustes(
        init="custom", initial_Q=_signs(index, X.shape[1]), **options
    ).fit(X, Y)
    # Keep only the small Q and scalar score, not every n-by-m transport plan.
    return float(fit.score_), index, fit.Q_


def _parallel_backend(workers):
    # reticulate.import_from_path() removes its temporary sys.path entry after
    # import. Add the module directory in each child before unpickling jobs.
    return parallel_config(
        backend="loky",
        n_jobs=workers,
        inner_max_num_threads=1,
        initializer=site.addsitedir,
        initargs=(str(Path(__file__).resolve().parent),),
    )


def parallel_seedless_alignment(
    X, Y, workers=4, align_kws=None, min_parallel_starts=32
):
    """Return the same winning alignment as exhaustive serial initialization.

    Ties choose the lowest initialization index, as in numpy.argmin upstream.
    Small searches stay serial to avoid process startup overhead. Worker BLAS
    threads are capped at one to avoid nested CPU oversubscription.
    """
    X, Y = check_array(X), check_array(Y)
    if X.shape[1] != Y.shape[1]:
        raise ValueError("Embedding dimensions must agree.")
    if not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer.")
    options = dict(align_kws or {})
    if {"init", "initial_Q", "initial_P"} & options.keys():
        raise ValueError("The exhaustive search defines its own initializations.")
    starts = 2 ** X.shape[1]
    if workers == 1 or starts < min_parallel_starts:
        with threadpool_limits(limits=1, user_api="blas"):
            fit = SeedlessProcrustes(init="2d", **options).fit(X, Y)
        return {
            "Q": fit.Q_,
            "initial_Q": fit.selected_initial_Q_,
            "score": float(fit.score_),
            "n_starts": starts,
        }

    with _parallel_backend(workers):
        results = Parallel(return_as="generator")(
            delayed(_fit_start)(index, X, Y, options) for index in range(starts)
        )
        # Consume ordered results incrementally; memory does not grow with
        # the number of full transport plans or depend on completion order.
        best = min(results, key=lambda result: (result[0], result[1]))
    score, index, Q = best
    return {
        "Q": Q,
        "initial_Q": _signs(index, X.shape[1]),
        "score": score,
        "n_starts": starts,
    }


def latent_distribution_test_parallel(
    X,
    Y,
    n_bootstraps=300,
    workers=4,
    random_state=None,
    align_kws=None,
    min_parallel_starts=32,
):
    """Align first, then call the unchanged library test on aligned embeddings."""
    # R passes unsigned 32-bit seeds as doubles, since R integers are signed.
    if random_state is not None:
        random_state = int(random_state)
    # Keep the same worker configuration through alignment, size correction,
    # and bootstrapping, so joblib can reuse processes between phases/calls.
    with threadpool_limits(limits=1, user_api="blas"), _parallel_backend(workers):
        alignment = parallel_seedless_alignment(
            X,
            Y,
            workers=workers,
            align_kws=align_kws,
            min_parallel_starts=min_parallel_starts,
        )
        result = latent_distribution_test(
            np.asarray(X) @ alignment["Q"],
            np.asarray(Y),
            input_graph=False,
            align_type=None,
            n_bootstraps=n_bootstraps,
            workers=workers,
            random_state=random_state,
        )
    # Restore the original-coordinate alignment metadata: the library sees
    # inputs that are already aligned, so its own Q is an identity matrix.
    result.misc_dict["Q"] = alignment["Q"]
    return result
