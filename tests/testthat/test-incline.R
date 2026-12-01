# Adjustment of times for slope in 'sc' networks

# Edges of ways, each way being a straight line of points at distances `at`
# along it, with heights `z`
way_edges <- function (at, z, way = "w1") {
    n <- length (at)
    data.frame (
        .vx0 = paste (way, seq_len (n - 1L)),
        .vx1 = paste (way, seq_len (n - 1L) + 1L),
        edge_ = paste (way, "e", seq_len (n - 1L)),
        object_ = way,
        d = diff (at),
        dz = diff (z)
    )
}

gradient <- function (graph, ...) {
    x <- list (object_link_edge = graph [, c ("edge_", "object_")])
    dodgr:::sc_incline_gradient (graph, x, "foot", ...)$incline_s
}

test_that ("gradients do not depend on how an even slope is divided", {
    for (at in list (c (0, 200), seq (0, 200, 2), c (0, 1, 90, 91, 200))) {
        s <- gradient (way_edges (at, at * 0.1))
        expect_equal (s, rep (0.1, length (at) - 1L))
    }
})

test_that ("gradients are net rises over windows along each way", {
    # A spike of 10 m at one point of a flat way, between 2 m edges
    at <- seq (0, 200, 2)
    z <- ifelse (at == 100, 10, 0)
    g <- way_edges (at, z)
    s <- gradient (g)
    expect_lte (max (abs (s)), 10 / 40)
    expect_equal (sum (s * g$d), 0)

    # Row order does not matter
    i <- sample (nrow (g))
    x <- list (object_link_edge = g [, c ("edge_", "object_")])
    s_i <- dodgr:::sc_incline_gradient (g [i, ], x, "foot")$incline_s
    expect_equal (s_i, s [i])

    # Ways are kept separate, as are unconnected parts of one way
    g <- rbind (
        way_edges (c (0, 10), c (0, 1), "w1"),
        way_edges (c (0, 10), c (0, 0), "w2")
    )
    expect_equal (gradient (g), c (0.1, 0))
    g$object_ <- "w1"
    expect_equal (gradient (g), c (0.1, 0))
})

test_that ("gradients are limited, and finite for odd data", {
    expect_equal (gradient (way_edges (c (0, 1), c (0, 50))), 0.35)
    expect_equal (gradient (way_edges (c (0, 1), c (50, 0))), -0.35)
    expect_equal (gradient (way_edges (c (0, 0), c (0, 5))), 0)
    g <- way_edges (c (0, 10, 20), c (0, 1, NA))
    expect_equal (gradient (g), c (0.1, 0.1))
    expect_equal (gradient (way_edges (c (0, 10), c (NA, NA))), 0)
})

test_that ("slope factors for foot and bicycle", {
    factor_of <- function (s, wt_profile) {
        g <- data.frame (time = 1, time_weighted = 2, incline_s = s)
        res <- dodgr:::times_by_incline (g [rep (1, length (s)), ] |>
            transform (incline_s = s), wt_profile)
        expect_equal (res$time_weighted, 2 * res$time)
        expect_false ("incline_s" %in% names (res))
        res$time
    }

    f <- factor_of (c (0, 0.05, -0.05, -0.35), "bicycle")
    expect_equal (f, c (1, 1.55, 1 / 1.35, 0.5))
    # continuous at zero, and a climb and descent are slower than flat ground
    expect_equal (factor_of (c (-1e-9, 1e-9), "bicycle"), c (1, 1))
    expect_gt (sum (factor_of (c (0.05, -0.05), "bicycle")), 2)

    f <- factor_of (c (0, -0.05, 0.05), "foot")
    expect_equal (f, exp (3.5 * c (0, -0.05, 0.05)))
})

test_that ("waiting times are not adjusted for slope", {
    g <- data.frame (
        time = 15, time_weighted = 10, incline_s = 0.1, signal_wait = 5
    )
    res <- dodgr:::times_by_incline (g, "bicycle")
    expect_equal (res$time, 10 * 2.1 + 5)
    expect_equal (res$time_weighted, 10 * 2.1)
    expect_false ("signal_wait" %in% names (res))
})

test_that ("each direction of a weighted network has its own slope", {
    hsc <- sf_to_sc (hampi)
    # An even slope, rising to the east at about 1 in 20
    hsc$vertex$z_ <- (hsc$vertex$x_ - min (hsc$vertex$x_)) * 111000 * 0.05
    hsc0 <- hsc
    hsc0$vertex$z_ <- NULL

    for (wt in c ("foot", "bicycle")) {
        net <- weight_streetnet (hsc, wt_profile = wt)
        flat <- weight_streetnet (hsc0, wt_profile = wt)
        expect_false (any (c ("incline_s", "signal_wait") %in% names (net)))
        expect_false (any (c ("incline_s", "signal_wait") %in% names (flat)))

        z <- stats::setNames (hsc$vertex$z_, hsc$vertex$vertex_)
        expect_equal (net$dz, unname (z [net$.vx1] - z [net$.vx0]))

        key <- function (x) paste (x$.vx0, x$.vx1, x$object_)
        ratio <- net$time / flat$time [match (key (net), key (flat))]
        up <- which (net$dz / net$d > 0.04)
        down <- which (net$dz / net$d < -0.04)
        expect_gt (length (up), 0L)
        # Gradients are averages along ways, so a few edges on bends differ in
        # direction from their windows
        if (wt == "bicycle") {
            expect_gt (mean (ratio [up] > 1), 0.95)
            expect_gt (mean (ratio [down] < 1), 0.95)
            expect_gte (min (ratio, na.rm = TRUE), 0.5 - 1e-8)
        } else {
            expect_gt (mean (ratio [up]), mean (ratio [down]))
        }
        # no edge exceeds the factor of the steepest permitted gradient
        max_ratio <- ifelse (wt == "foot", exp (3.5 * 0.35), 1 + 11 * 0.35)
        expect_lte (max (ratio, na.rm = TRUE), max_ratio + 1e-8)
    }

    # Contra-flow edges keep twice the real time as weighted time
    net <- weight_streetnet (hsc, wt_profile = "bicycle")
    contra <- which (net$d_weighted == 2 * net$d)
    expect_equal (net$time_weighted [contra], 2 * net$time [contra])

    # Each contracted edge has the sum of the directed times of its edges
    netc <- dodgr_contract_graph (net)
    map <- dodgr:::get_edge_map (netc)
    id <- function (x) as.character (x$edge_)
    sums <- tapply (
        net$time [match (map$edge_old, id (net))],
        map$edge_new, sum
    )
    i <- match (names (sums), id (netc))
    expect_gt (sum (!is.na (i)), 0L)
    expect_equal (netc$time [i [!is.na (i)]], unname (c (sums [!is.na (i)])))
})
