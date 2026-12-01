# definitions used in weight_streetnet.sc, including functions for time-based
# network weighting.

has_elevation <- function (x) {

    "z_" %in% names (x$vertex)
}

check_sc <- function (x) {

    if (!inherits (x, "osmdata_sc")) {
        stop (
            "weight_streetnet currently only works for 'sc'-class objects ",
            "extracted with osmdata::osmdata_sc."
        )
    }
}

# First step of edge extraction: join x and y coordinates
extract_sc_edges_xy <- function (x) {

    rename0 <- c (.vx0_x = "x_", .vx0_y = "y_", .vx0_z = "z_")
    rename1 <- c (.vx1_x = "x_", .vx1_y = "y_", .vx1_z = "z_")
    if (!has_elevation (x)) {
        rename0 <- rename0 [1:2]
        rename1 <- rename1 [1:2]
    }

    dplyr::left_join (
        x$edge, x$vertex,
        by = c (".vx0" = "vertex_"),
        multiple = "all"
    ) %>%
        dplyr::rename (!!rename0) %>%
        dplyr::left_join (
            x$vertex,
            by = c (".vx1" = "vertex_"),
            multiple = "all"
        ) %>%
        dplyr::rename (!!rename1)
}

sc_edge_dist <- function (graph) {

    # no visible binding notes:
    .vx0_z <- .vx1_z <- NULL

    # Get geodist measure, noting that graph has no hash at this stage, so full
    # calculation will be executed.
    measure <- get_geodist_measure (graph)

    xy0 <- as.data.frame (graph [, c (".vx0_x", ".vx0_y")])
    xy1 <- as.data.frame (graph [, c (".vx1_x", ".vx1_y")])
    graph$d <- geodist::geodist (xy0, xy1, paired = TRUE, measure = measure)
    if (".vx0_z" %in% names (graph) && ".vx1_z" %in% names (graph)) {
        graph <- dplyr::mutate (graph, "dz" = .vx1_z - .vx0_z) %>%
            dplyr::select (-c (.vx0_z, .vx1_z))
    }
    return (graph)
}

extract_sc_edges_highways <- function (graph, x, wt_profile, wt_profile_file,
                                       keep_cols) {

    # no visible binding notes:
    native_ <- key <- `:=` <- value <- NULL # nolint

    surface <- get_surface_speeds (wt_profile, wt_profile_file)
    if (nrow (surface) > 0) {
        keep_cols <- c (keep_cols, unique (surface$key))
    }

    if (length (keep_cols) > 0L) {

        keys <- unique (x$object$key)
        keep_names <- unique (keep_cols [which (keep_cols %in% keys)])
    }

    graph <- dplyr::left_join (graph, x$object_link_edge, by = "edge_") %>%
        dplyr::select (-native_)
    for (k in keep_names) {
        objs <- dplyr::filter (x$object, key == k)
        graph <- dplyr::left_join (graph, objs, by = "object_") %>%
            dplyr::rename (!!dplyr::quo_name (k) := value) %>%
            dplyr::select (-key)
    }

    convert_hw_types_to_bool (graph, wt_profile)
}

convert_hw_types_to_bool <- function (graph, wt_profile) {

    if (!"oneway" %in% names (graph)) {
        return (graph)
    }
    if (is.logical (graph$oneway)) {
        return (graph)
    }

    if (!(is.character (wt_profile) || is.data.frame (wt_profile))) {
        return (graph)
    }

    if (!is.character (wt_profile)) {
        wt_profile <- unique (wt_profile$name)
    }

    graph <- convert_oneway_flags (graph)

    bikeflags <- grep ("oneway.*bicycle|bicycle.*oneway", names (graph))
    if ("oneway" %in% names (graph) ||
        (length (bikeflags) == 1 && wt_profile == "bicycle")) {

        graph <- set_oneway_flags (graph, bikeflags, wt_profile)
    }

    return (graph)
}

convert_oneway_flags <- function (graph) {

    if (!"oneway" %in% names (graph)) {
        return (graph)
    }

    oneway_keys <- tolower (substring (names (table (graph$oneway)), 1, 1))
    if (length (oneway_keys) > 2L) {
        warning (
            "'oneway' column has ambiguous values; ",
            "should be TRUE/FALSE or 'yes'/'no' only",
            call. = FALSE
        )
        oneway_keys <- oneway_keys [oneway_keys %in% c ("0", "1", "y", "n", "t", "f")]
    }
    if (all (oneway_keys %in% c ("0", "1"))) {
        graph$oneway <- as.logical (graph$oneway)
    } else if (all (oneway_keys %in% c ("y", "n"))) {
        graph$oneway <- tolower (substring (graph$oneway, 1, 1))
        graph$oneway <- graph$oneway == "y"
    } else if (all (oneway_keys %in% c ("t", "f"))) {
        graph$oneway <- tolower (substring (graph$oneway, 1, 1))
        graph$oneway <- graph$oneway == "t"
    }

    return (graph)
}

set_oneway_flags <- function (graph, bikeflags, wt_profile) {

    if (length (bikeflags) == 1) {
        # oneway:bicycle doesn't enquote properly, so:
        names (graph) [bikeflags] <- "oneway_bicycle"

        index <- which (!graph$oneway_bicycle %in% c ("no", "yes"))
        if (length (index) > 0) {
            graph$oneway_bicycle [index] <- "no"
        }
        graph$oneway_bicycle <-
            graph$oneway_bicycle != "no"

        if (wt_profile == "bicycle") {
            graph$oneway <- graph$oneway_bicycle
            graph$oneway_bicycle <- NULL
        }
    }

    return (graph)
}

weight_sc_edges <- function (graph, wt_profile, wt_profile_file, type_col = "highway") {

    # no visible binding notes:
    value <- d <- d_weighted <- NULL

    wp <- get_profile (wt_profile, wt_profile_file)
    wp <- wp [, c ("way", "value")]

    res <- dplyr::left_join (graph, wp, by = stats::setNames ("way", type_col)) %>%
        dplyr::filter (!is.na (value)) %>%
        dplyr::mutate (d_weighted = ifelse (value == 0, NA, d / value)) %>%
        dplyr::filter (!is.na (d_weighted)) %>%
        dplyr::select (-value)

    if (wt_profile %in% c ("foot", "bicycle")) {
        index <- which (res [[wt_profile]] == "no")
        if (length (index) > 0L) {
            res <- res [-index, ]
        }
        # Plus remove any untagged "motorway" or "trunk" edges
        index <- grep ("^(motorway|trunk)", res [[type_col]])
        if (length (index) > 0L) {
            res <- res [-index, ]
        }
    }

    return (res)
}

# Set maximum speed for each edge.
set_maxspeed <- function (graph, wt_profile, wt_profile_file, type_col) {

    if (!"maxspeed" %in% names (graph)) {
        graph$maxspeed <- NA_real_
    } # nocov
    if (!type_col %in% names (graph)) {
        return (graph)
    } # nocov

    maxspeed <- rep (NA_real_, nrow (graph))
    index <- grep ("mph", graph$maxspeed, fixed = TRUE)
    maxspeed [index] <- as.numeric (gsub (
        "[^[:digit:]. ]", "",
        graph$maxspeed [index]
    ))
    maxspeed [index] <- maxspeed [index] * 1.609344

    index <- seq_len (nrow (graph)) [!(seq_len (nrow (graph)) %in% index)]
    maxspeed_char <- graph$maxspeed [index] # character string
    # some maxspeeds have two values, where the 1st is generally the "default"
    # value. This gsub extracts those only:
    maxspeed_char <- gsub ("[[:punct:]].*$", "", maxspeed_char)
    # some (mostly Austria and Germany) have "maxspeed:walk" for living streets.
    # This has no numeric value, but is replaced here with 10km/h
    maxspeed_char <- gsub ("walk", "10", maxspeed_char, fixed = TRUE)
    maxspeed_char <- gsub ("none", NA, maxspeed_char, fixed = TRUE)
    index2 <- which (!(is.na (maxspeed_char) |
        maxspeed_char == "" |
        maxspeed_char == "NA"))
    index2 <- index2 [which (!grepl ("[[:alpha:]]", maxspeed_char [index2]))]

    maxspeed_numeric <- rep (NA_real_, length (index))
    maxspeed_numeric [index2] <- as.numeric (maxspeed_char [index2])
    maxspeed [index] <- maxspeed_numeric

    graph$maxspeed <- maxspeed
    # Those are the OSM values. Edges which do not specify maxspeed values are
    # then allocated the values defined by the specified profile, except for
    # "motorcar" profiles, which replace maxspeeds with median values for each
    # way type.
    if (wt_profile == "motorcar") {

        med_speeds <- vapply (
            unique (graph [[type_col]]), function (h) {
                stats::median (graph$maxspeed [graph [[type_col]] == h],
                    na.rm = TRUE
                )
            },
            numeric (1L)
        )
        wp_index <- match (graph [[type_col]], names (med_speeds))
        index <- which (is.na (graph$maxspeed))
        graph$maxspeed [index] <- med_speeds [wp_index [index]]

    }

    # Then fill any NA maxspeed values from weight profile
    wp <- get_profile (wt_profile, wt_profile_file)

    wp_index <- match (graph [[type_col]], wp$way)
    graph_index <- which (!is.na (wp_index))
    wp_index <- wp_index [graph_index]
    maxspeed <- cbind (graph$maxspeed, rep (NA, nrow (graph)))
    maxspeed [graph_index, 2] <- wp$max_speed [wp_index]

    if (wt_profile == "motorcar") {
        index <- which (is.na (maxspeed [, 1]))
        graph$maxspeed [index] <- maxspeed [index, 2]
    } else {
        # choose minimal maxspeed value
        graph$maxspeed <- apply (maxspeed, 1, function (i) {
            ifelse (all (is.na (i)),
                NA_real_,
                min (i, na.rm = TRUE)
            )
        })
    }

    na_highways <- wp$way [which (is.na (wp$max_speed))]
    graph$maxspeed [graph [[type_col]] %in% na_highways] <- NA_real_
    # Also set weighted distance for all these to NA:
    # gr_cols <- dodgr_graph_cols (graph)
    # graph [[gr_cols$d_weighted]] [graph [[type_col]] %in% na_highways] <- NA_real_

    if (wt_profile %in% c ("horse", "wheelchair") ||
        !"surface" %in% names (graph)) {
        return (graph)
    }

    # And then repeat for max speeds according to surface profiles
    if (wt_profile != "motorcar") {
        s <- get_surface_speeds (wt_profile, wt_profile_file)
        s <- s [s$name == wt_profile, c ("key", "value", "max_speed")]
        surf_vals <- unique (graph$surface [graph$surface != "NA"])
        surf_speeds <- s$max_speed [match (surf_vals, s$value)]
        surf_vals <- surf_vals [!is.na (surf_speeds)]
        surf_speeds <- surf_speeds [!is.na (surf_speeds)]

        surf_index <- match (graph$surface, surf_vals)
        graph_index <- which (!is.na (surf_index))
        surf_index <- surf_index [graph_index]
        maxspeed <- cbind (
            as.numeric (graph$maxspeed),
            rep (NA_real_, nrow (graph))
        )
        maxspeed [graph_index, 2] <- surf_speeds [surf_index]
        graph$maxspeed <- apply (maxspeed, 1, function (i) {
            ifelse (all (is.na (i)),
                NA_real_,
                min (i, na.rm = TRUE)
            )
        })
    }

    graph$surface <- NULL

    return (graph)
}

# adjust weighted distances according to numbers of lanes
weight_by_num_lanes <- function (graph, wt_profile) {

    # only weight these profiles:
    profile_names <- c ("foot", "bicycle", "wheelchair", "horse")
    if (!(wt_profile %in% profile_names && "lanes" %in% names (graph))) {
        return (graph)
    } # nocov

    lns <- c (4, 5, 6, 7, 8)
    wts <- c (0.05, 0.05, 0.1, 0.1, 0.2)
    for (i in seq_along (lns)) {
        index <- which (graph$lanes == lns [i])
        if (i == length (lns)) {
            index <- which (graph$lanes >= lns [i])
        }
        graph$d_weighted [index] <- graph$d_weighted [index] * (1 + wts [i])
    }

    graph$lanes <- NULL

    return (graph)
}

# Convert distances in metres to time in seconds. Up to this point, distances
# have been weighted for type of way (via
# weighting_profiles$weighting_profiles), and there is a maxspeed column
# reflecting profile values plus effect of different surfaces.
# The time is distance scaled by maxspeed, and time_weighted is d_weighted
# scaled by maxspeed
calc_edge_time <- function (graph, wt_profile) {

    gr_cols <- dodgr_graph_cols (graph)
    speed_m_per_s <- graph$maxspeed * 1000 / 3600 # maxspeeds are km/hr
    graph$time <- graph [[gr_cols$d]] / speed_m_per_s
    graph$time_weighted <- graph [[gr_cols$d_weighted]] / speed_m_per_s

    graph$maxspeed <- NULL

    return (graph)
}

# Gradient of each edge of an 'sc' network, in the direction from ".vx0" to
# ".vx1", used to adjust times for slope. Elevations come from rasters with
# cells which are generally much larger than edges are long, so height changes
# of single edges give unrealistic gradients. Each way is instead divided into
# windows of equal length, of about `window` metres, and each edge is given the
# net height change over its window divided by the length of that window,
# limited to `max_grad` in either direction. The measured height change of each
# edge remains in the "dz" column.
sc_incline_gradient <- function (graph, x, wt_profile,
                                 window = 50, max_grad = 0.35) {

    if (!("dz" %in% names (graph) && wt_profile %in% c ("foot", "bicycle")) ||
        nrow (graph) == 0L) {
        return (graph)
    }

    # Order edges along each way, as given in 'object_link_edge':
    ole <- x$object_link_edge
    pos <- match (
        paste (graph$edge_, graph$object_),
        paste (ole$edge_, ole$object_)
    )
    index <- order (graph$object_, pos)
    n <- length (index)

    object <- as.character (graph$object_ [index])
    vx0 <- graph$.vx0 [index]
    vx1 <- graph$.vx1 [index]
    d <- graph$d [index]
    dz <- graph$dz [index]

    # A new run starts with each way, and wherever consecutive edges of a way
    # do not join:
    joins <- object [-1L] == object [-n] & vx0 [-1L] == vx1 [-n]
    run_start <- c (TRUE, is.na (joins) | !joins)
    run <- cumsum (run_start)

    # Assign each edge to a window by the position of its mid-point:
    d_cum <- cumsum (d)
    d_mid <- d_cum - d / 2 - (d_cum - d) [run_start] [run]
    len <- as.vector (rowsum (d, run, reorder = FALSE)) [run]
    num <- pmax (1, round (len / window))
    bin <- ifelse (len > 0, pmin (floor (d_mid * num / len), num - 1), 0)
    win <- cumsum (run_start | c (TRUE, bin [-1L] != bin [-n]))

    # Edges with unknown height changes take the gradient of the rest of their
    # window, and windows with no known height changes or no length are flat.
    known <- is.finite (dz)
    rise <- as.vector (rowsum (ifelse (known, dz, 0), win, reorder = FALSE))
    run_length <- as.vector (rowsum (ifelse (known, d, 0), win, reorder = FALSE))
    s <- ifelse (run_length > 0, rise / run_length, 0)
    s <- pmin (pmax (s, -max_grad), max_grad)

    graph$incline_s <- NA_real_
    graph$incline_s [index] <- s [win]

    return (graph)
}

# Adjust both real and weighted times for slope, using the "incline_s" gradient
# of each edge in its direction of travel. Waiting times at traffic signals, in
# "signal_wait", are not affected. Both of these temporary columns are removed.
times_by_incline <- function (graph, wt_profile) {

    wait <- graph$signal_wait
    if (is.null (wait)) {
        wait <- 0
    }
    s <- graph$incline_s
    graph$signal_wait <- graph$incline_s <- NULL

    if (is.null (s) || !wt_profile %in% c ("foot", "bicycle")) {
        return (graph)
    }

    if (wt_profile == "foot") {
        # Used to just be
        # [Naismith's Rule](https://en.wikipedia.org/wiki/Naismith%27s_rule)
        # time <- time + dz / 10
        # but updated to Tobler's hiking rule; see issue #124. The factor is
        # relative to the speed on flat ground.
        cost <- exp (3.5 * (abs (s + 0.05) - 0.05))
    } else {
        # Climbing:
        # http://theclimbingcyclist.com/gradients-and-cycling-how-much-harder-are-steeper-climbs/ # nolint
        # http://cycleseven.org/effect-of-hills-on-cycling-effort
        # The latter argues for a linear relationship with a reduction in speed
        # of "about 11% for every 1% change in steepness". For 0.01 to translate
        # to 0.11, it needs to be multiplied by 0.11 / 0.01, or 11.
        # Descending: speed increases by 7% for every 1% of steepness, up to
        # twice the speed on flat ground, beyond which riders are presumed to
        # brake.
        cost <- ifelse (s > 0, 1 + 11 * s, pmax (0.5, 1 / (1 - 7 * s)))
    }

    graph$time <- (graph$time - wait) * cost + wait
    graph$time_weighted <- graph$time_weighted * cost

    return (graph)
}

sc_traffic_lights <- function (graph, x, wt_profile, wt_profile_file) {

    # no visible binding NOTES:
    object_ <- NULL

    wait <- get_turn_penalties (wt_profile, wt_profile_file)$traffic_lights
    if (length (wait) == 0) wait <- 0

    # first for intersections marked as crossings
    crossings <- traffic_light_objs (x) # way IDs
    objs <- x$object %>% dplyr::filter (object_ %in% crossings$crossings)
    oles <- x$object_link_edge %>% dplyr::filter (object_ %in% objs$object_)
    # Then the actual nodes with the traffic lights
    nodes <- traffic_signal_nodes (x)
    time0 <- graph$time
    # Increment waiting times for edges ending at those nodes
    index <- which (graph$edge_ %in% oles$edge_ &
        graph$.vx1 %in% nodes)
    graph$time [index] <- graph$time [index] + wait

    # then all others with nodes simply marked as traffic lights - match
    # those to *start* nodes and simply add the waiting time
    index2 <- which (graph$.vx0 %in% nodes &
        !graph$.vx0 %in% graph$.vx0 [index])
    graph$time [index2] <- graph$time [index2] + wait

    # Recorded so that waiting times are not adjusted for slope:
    graph$signal_wait <- graph$time - time0

    return (graph)
}

rm_duplicated_edges <- function (graph) {

    gr_cols <- dodgr_graph_cols (graph)
    ft <- paste0 (graph [[gr_cols$from]], "-", graph [[gr_cols$to]])
    ft_un <- unique (ft)
    ft_dupl <- ft [which (duplicated (ft))]

    # Get dual indices into ft of duplicate entries:
    i1 <- match (ft_dupl, ft)
    ft_mod <- ft
    ft_mod [i1] <- paste0 (ft_mod [i1], "---")
    i2 <- match (ft_dupl, ft_mod)

    index <- cbind (i1, i2)

    removes <- apply (index, 1, function (i) {
        ifelse (
            graph [[gr_cols$d]] [i [1]] > graph [[gr_cols$d]] [i [2]],
            i [1],
            i [2]
        )
    })
    if (length (removes) > 0L) {
        graph <- graph [-removes, ]
    }
    return (graph)
}

# up to that point, all edges are non-duplicated, and so need to be duplicated
# for non-oneway. Note that strict accordance with oneway flags for "bicycle"
# routing can generate unroutable networks. The following implements the more
# realistic procedure of duplicting oneway edges for bicycle routing, but at
# twice the weighted distance/time values.
sc_duplicate_edges <- function (x, wt_profile) {

    oneway_modes <- c (
        "bicycle", "moped", "motorcycle", "motorcar", "goods",
        "hgv", "psv"
    )

    index <- seq_len (nrow (x))
    if (wt_profile %in% oneway_modes) {
        if ("junction" %in% names (x)) {
            x$oneway [x$junction == "roundabout"] <- TRUE # #175
        }
        index <- which (!x$oneway | is.na (x$oneway))
    }

    xnew <- x [index, ]
    xnew <- swap_cols (xnew, ".vx0", ".vx1")
    xnew <- swap_cols (xnew, ".vx0_x", ".vx1_x")
    xnew <- swap_cols (xnew, ".vx0_y", ".vx1_y")
    xnew$edge_ <- rcpp_gen_hash (nrow (xnew), 10)
    xnew <- reverse_incline (xnew)

    num_contra <- 0L
    if (wt_profile == "bicycle") {
        index <- which (x$oneway)
        xnew2 <- x [index, ]
        xnew2 <- swap_cols (xnew2, ".vx0", ".vx1")
        xnew2 <- swap_cols (xnew2, ".vx0_x", ".vx1_x")
        xnew2 <- swap_cols (xnew2, ".vx0_y", ".vx1_y")
        xnew2$edge_ <- rcpp_gen_hash (nrow (xnew2), 10)
        xnew2 <- reverse_incline (xnew2)
        xnew2$d_weighted <- xnew2$d * 2
        num_contra <- nrow (xnew2)

        xnew <- rbind (xnew, xnew2)
    }

    res <- rbind (x, xnew)
    res$oneway <- NULL

    # Each direction now has its own gradient:
    res <- times_by_incline (res, wt_profile)

    # Contra-flow edges, which are the final rows, have twice the real time:
    contra <- nrow (res) - num_contra + seq_len (num_contra)
    res$time_weighted [contra] <- res$time [contra] * 2

    return (res)
}

# Height changes and gradients of reversed edges have the opposite sign
reverse_incline <- function (x) {

    for (col in intersect (c ("dz", "incline_s"), names (x))) {
        x [[col]] <- -x [[col]]
    }
    return (x)
}

swap_cols <- function (x, cola, colb) {

    temp <- x [[cola]]
    x [[cola]] <- x [[colb]]
    x [[colb]] <- temp
    return (x)
}


# traffic lights for pedestrians
# https://wiki.openstreetmap.org/wiki/Tag:highway%3Dtraffic_signals#Complex_intersections # nolint

# return silicate "object" instances -> OSM ways IDs asosicated with given sets
# of key-val pairs
get_key_val_pair <- function (x, kv) {

    # no visible binding notes:
    key <- value <- object_ <- NULL

    xo <- lapply (kv, function (i) {
        dplyr::filter (x$object, key == i [1], value == i [2]) %>%
            dplyr::select (object_) %>%
            dplyr::pull (object_)
    })
    xo <- table (do.call (c, xo))

    res <- NULL
    if (any (xo == length (kv))) {
        res <- names (xo) [which (xo == length (kv))]
    } # nocov - not tested

    return (res)
}

get_key_val_pair_node <- function (x, kv) {

    # no visible binding notes:
    key <- value <- vertex_ <- NULL

    if (is.null (x$nodes)) {
        return (NULL)
    }

    xo <- lapply (kv, function (i) {
        dplyr::filter (x$nodes, key == i [1], value == i [2]) %>%
            dplyr::select (vertex_) %>%
            dplyr::pull (vertex_)
    })
    unique (unlist (xo))
}

# Get all OSM way IDs associated with traffic lights from osmdata_sc object x
traffic_light_objs <- function (x) {

    # 1. Traffic signal without intersection (e.g. before bridge), no pedestrian
    # crossing
    x1 <- get_key_val_pair (
        x,
        list (
            c ("highway", "traffic_signals"),
            c ("crossing", "no")
        )
    )

    # 2. Pedestrian crossing without intersection
    x2a <- get_key_val_pair (
        x,
        list (
            c ("highway", "crossing"),
            c ("crossing", "traffic_signals")
        )
    )
    x2b <- get_key_val_pair (
        x,
        list (
            c ("highway", "traffic_signals"),
            c ("crossing", "traffic_signals")
        )
    )
    x2_forw <- get_key_val_pair (
        x,
        list (
            c ("highway", "traffic_signals"),
            c ("crossing", "no"),
            c ("traffic_signals:direction", "forward")
        )
    )
    x2_back <- get_key_val_pair (
        x,
        list (
            c ("highway", "traffic_signals"),
            c ("crossing", "no"),
            c ("traffic_signals:direction", "backward")
        )
    )

    # 3. Simple Intersection
    x3a <- get_key_val_pair (
        x,
        list (
            c ("highway", "traffic_signals"),
            c ("crossing", "traffic_signals")
        )
    )
    x3b <- get_key_val_pair (
        x,
        list (
            c ("highway", "traffic_signals"),
            c ("crossing", "no")
        )
    )
    x3c <- get_key_val_pair (
        x,
        list (
            c ("highway", "crossing"),
            c ("crossing", "traffic_signals")
        )
    )

    # 4. Intersection of divided and undivided highway with no lights
    crossings <- get_key_val_pair (
        x,
        list (
            c ("highway", "footway"),
            c ("footway", "crossing")
        )
    )

    xout <- unique (c (x1, x2a, x2b, x3a, x3b, x3c))
    list (
        "both" = xout,
        "forward" = x2_forw,
        "back" = x2_back,
        "crossings" = crossings
    )
}

# Get all OSM node IDs that are traffic lights from osmdata_sc object x
traffic_signal_nodes <- function (x) {

    x1 <- get_key_val_pair_node (x, list (c ("highway", "traffic_signals")))
    x2 <- get_key_val_pair_node (x, list (
        c ("highway", "crossing"),
        c ("crossing", "traffic_signals")
    ))
    unique (c (x1, x2))
}
