utils::globalVariables(c(
    ".", ":=", "pos", "width", "bin", "depth", "snp", "chrom",
    "value", "source", "channel", "type", "note",
    "k", "fraction", "probability", "law", "start", "end", "step"
))

#' Choose a bin width that stays under a site budget
#'
#' @param pos Integer genomic coordinates on one chromosome
#' @param maxBins Maximum number of bins
#' @return Bin width in bases
#' @keywords internal
#' @noRd
.binWidth <- function(pos, maxBins) {
    span <- max(pos) - min(pos)
    if (!is.finite(span) || span <= 0) {
        return(1L)
    }
    as.integer(max(1, ceiling(span / maxBins)))
}

#' Plot binned coverage and SNP density
#'
#' Plot mean coverage and SNP density in genomic bins.
#'
#' @details
#' Whole-chromosome tracks use fixed-width bins rather than one point per
#' site, so a long contig stays readable. SNP density is the number of
#' labelled SNP positions per kilobase. Without \code{target} that track is
#' zero on bins that contain sites. A bin with no sites is drawn as a grey
#' band, and the line stops there. A coverage filter removes stretches of
#' the chromosome from the table, and those stretches are the grey bands
#' rather than a slope between the neighbouring bins. \code{maxBins} is the
#' maximum number of bins on one chromosome.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param target Optional SNP positions as a \code{GRanges}
#' @param maxBins Maximum number of bins on one chromosome. Default value
#'     is 2000
#' @return A ggplot object with one column per chromosome and two rows,
#'     mean depth and SNP density
#' @examples
#' sites <- data.frame(
#'     position = paste0("chr1:", c(1000, 5000, 9000)),
#'     reference = c("A", "A", "A"),
#'     A = c(20L, 10L, 30L),
#'     C = c(0L, 8L, 0L),
#'     G = c(0L, 0L, 0L),
#'     T = c(0L, 0L, 1L),
#'     stringsAsFactors = FALSE
#' )
#' sites <- asSiteTable(sites)
#' labels <- GenomicRanges::GRanges(
#'     "chr1", IRanges::IRanges(5000L, width = 1L)
#' )
#' plotSnpDensity(sites, labels, maxBins = 5)
#' @export
plotSnpDensity <- function(data, target = NULL, maxBins = 2000L) {
    if (!is.numeric(maxBins) || length(maxBins) != 1L || maxBins < 1) {
        stop("maxBins must be a positive number")
    }
    maxBins <- as.integer(maxBins)
    data <- .readPileup(data)
    tracks <- .densityTracks(data, target, maxBins)
    .densityPlot(tracks$long, tracks$gaps)
}

#' Bin coverage and SNP density, including empty bins
#'
#' @param data A frequency table
#' @param target Optional SNP labels
#' @param maxBins Maximum number of bins on one chromosome
#' @return A list with the long table and the gap intervals
#' @keywords internal
#' @noRd
.densityTracks <- function(data, target, maxBins) {
    parts <- .splitPosition(data$position)
    depth <- .depthAndAlt(data)
    isSnp <- rep(FALSE, nrow(data))
    if (!is.null(target)) {
        isSnp <- data$position %in% .readTarget(target)$position
    }
    dt <- data.table::data.table(
        chrom = parts$chrom,
        pos = parts$pos,
        depth = depth$total,
        snp = as.integer(isSnp)
    )
    dt[, width := .binWidth(pos, maxBins), by = chrom]
    dt[, bin := floor(as.numeric(pos) / as.numeric(width)) * as.numeric(width)]
    occupied <- dt[, .(
        depth = mean(depth),
        snp_per_kb = sum(snp) / (as.numeric(width[1L]) / 1000)
    ), by = .(chrom, bin)]
    grid <- dt[, {
        step <- as.numeric(width[1L])
        first <- floor(min(pos) / step) * step
        last <- floor(max(pos) / step) * step
        .(bin = seq(first, last, by = step), step = step)
    }, by = chrom]
    summary <- merge(grid, occupied, by = c("chrom", "bin"), all.x = TRUE)
    summary <- summary[order(summary$chrom, summary$bin), ]
    long <- rbind(
        data.frame(
            chrom = summary$chrom,
            bin = summary$bin,
            panel = "Mean depth",
            value = summary$depth,
            stringsAsFactors = FALSE
        ),
        data.frame(
            chrom = summary$chrom,
            bin = summary$bin,
            panel = "SNP per kb",
            value = summary$snp_per_kb,
            stringsAsFactors = FALSE
        )
    )
    long$panel <- factor(long$panel, levels = c("Mean depth", "SNP per kb"))
    list(long = long, gaps = .densityGaps(summary))
}

#' Draw the density panels and the empty-bin bands
#'
#' @param long One row per bin and panel
#' @param gaps Empty-bin intervals
#' @return A ggplot object
#' @keywords internal
#' @noRd
.densityPlot <- function(long, gaps) {
    plot <- ggplot2::ggplot(long, ggplot2::aes(x = bin, y = value))
    if (nrow(gaps) > 0L) {
        plot <- plot + ggplot2::geom_rect(
            data = gaps,
            ggplot2::aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE,
            fill = "grey85",
            colour = NA
        )
    }
    plot +
        ggplot2::geom_line() +
        ggplot2::facet_grid(panel ~ chrom, scales = "free_y") +
        ggplot2::theme_bw() +
        ggplot2::labs(
            x = "Genomic position",
            y = NULL,
            caption = if (nrow(gaps) > 0L) {
                "Grey bands have no sites in the table"
            } else {
                NULL
            }
        )
}

#' Grey bands for bins the site table does not contain
#'
#' @param summary One row per bin, with missing depth where the bin is empty
#' @return A data.frame of gap intervals for both panels
#' @keywords internal
#' @noRd
.densityGaps <- function(summary) {
    pieces <- lapply(split(summary, summary$chrom), function(part) {
        part <- part[order(part$bin), ]
        missing <- is.na(part$depth)
        if (!any(missing)) {
            return(NULL)
        }
        run <- rle(missing)
        endIndex <- cumsum(run$lengths)
        startIndex <- endIndex - run$lengths + 1L
        keep <- which(run$values)
        data.frame(
            chrom = part$chrom[startIndex[keep]],
            start = part$bin[startIndex[keep]],
            end = part$bin[endIndex[keep]] + part$step[endIndex[keep]],
            stringsAsFactors = FALSE
        )
    })
    gaps <- do.call(rbind, pieces)
    if (is.null(gaps) || nrow(gaps) == 0L) {
        return(data.frame(
            chrom = character(),
            start = numeric(),
            end = numeric(),
            panel = factor(character(), levels = c("Mean depth", "SNP per kb")),
            stringsAsFactors = FALSE
        ))
    }
    rownames(gaps) <- NULL
    both <- rbind(gaps, gaps)
    both$panel <- factor(
        rep(c("Mean depth", "SNP per kb"), each = nrow(gaps)),
        levels = c("Mean depth", "SNP per kb")
    )
    both
}

#' Keep the body of a channel histogram inside the panel
#'
#' @param counts Aggregated bars with the fraction already filled in
#' @param long Site-level counts used for the default cap
#' @param xmax \code{NULL}, \code{Inf} or one upper bound
#' Upper count shown in each channel panel
#'
#' @param long Stacked channel counts
#' @param xmax NULL, Inf or a number
#' @param channels Channel names
#' @return A named numeric vector
#' @keywords internal
#' @noRd
.channelCaps <- function(long, xmax, channels) {
    caps <- vapply(channels, function(channel) {
        if (!is.null(xmax)) {
            return(as.numeric(xmax))
        }
        values <- long$value[long$channel == channel]
        if (length(values) == 0L) {
            return(Inf)
        }
        as.numeric(max(
            stats::quantile(values, 0.99, names = FALSE, type = 1), 0
        ))
    }, numeric(1))
    names(caps) <- channels
    caps
}

#' Note for a zero bar that would flatten the panel
#'
#' @param counts Histogram rows
#' @param channels Channel names
#' @return A data.frame, or NULL
#' @keywords internal
#' @noRd
.zeroShareNotes <- function(counts, channels) {
    notes <- lapply(channels, function(channel) {
        part <- counts[counts$channel == channel, , drop = FALSE]
        zeros <- part[part$value == 0, , drop = FALSE]
        body <- part[part$value > 0, , drop = FALSE]
        if (nrow(zeros) == 0L || nrow(body) == 0L) {
            return(NULL)
        }
        if (max(zeros$fraction) >= 0.5 ||
            max(zeros$fraction) <= 2 * max(body$fraction)) {
            return(NULL)
        }
        zeros <- zeros[order(zeros$source), , drop = FALSE]
        bits <- paste0(
            round(100 * zeros$fraction), "% ",
            tolower(as.character(zeros$source))
        )
        data.frame(
            channel = channel,
            note = paste0("At 0: ", paste(bits, collapse = ", ")),
            stringsAsFactors = FALSE
        )
    })
    notes <- do.call(rbind, notes)
    if (is.null(notes) || nrow(notes) == 0L) {
        return(NULL)
    }
    notes$channel <- factor(notes$channel, levels = channels)
    notes
}

#' @return A list with the bars to plot and the zero-share notes
#' @keywords internal
#' @noRd
.displayChannelCounts <- function(counts, long, xmax) {
    if (!is.null(xmax) && (length(xmax) != 1L || is.na(xmax) ||
        (!is.finite(xmax) && xmax != Inf) || xmax < 0)) {
        stop("xmax must be NULL, Inf or a single non-negative number")
    }
    channels <- c("x1", "x2", "x3", "x4")
    caps <- .channelCaps(long, xmax, channels)
    counts <- counts[
        counts$value <= caps[as.character(counts$channel)], ,
        drop = FALSE
    ]
    notes <- .zeroShareNotes(counts, channels)
    if (!is.null(notes)) {
        counts <- counts[!(
            as.character(counts$channel) %in% notes$channel & counts$value == 0
        ), , drop = FALSE]
    }
    list(counts = counts, notes = notes)
}

#' Stack the four channels of one frequency table
#'
#' @param table A frequency table
#' @param source Series name
#' @return A long data.frame
#' @keywords internal
#' @noRd
.stackChannels <- function(table, source) {
    channels <- as.data.frame(.extractChannels(table), stringsAsFactors = FALSE)
    rows <- lapply(c("x1", "x2", "x3", "x4"), function(name) {
        data.frame(
            source = source,
            channel = name,
            value = channels[[name]],
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

#' Histogram fractions for the observed class and one simulation
#'
#' @param observed Observed frequency table
#' @param simulated Simulated frequency table
#' @return A list with \code{long} and \code{counts}
#' @keywords internal
#' @noRd
.channelFractions <- function(observed, simulated) {
    long <- rbind(
        .stackChannels(observed, "Observed"),
        .stackChannels(simulated, "Simulated")
    )
    long$value <- as.integer(round(long$value))
    counts <- as.data.frame(
        table(long$source, long$channel, long$value),
        stringsAsFactors = FALSE
    )
    names(counts) <- c("source", "channel", "value", "sites")
    counts <- counts[counts$sites > 0, , drop = FALSE]
    counts$value <- as.integer(as.character(counts$value))
    totals <- rowsum(
        counts$sites,
        paste(counts$source, counts$channel, sep = "\r")
    )
    counts$fraction <- counts$sites / as.numeric(
        totals[paste(counts$source, counts$channel, sep = "\r"), 1L]
    )
    counts$channel <- factor(counts$channel, levels = c("x1", "x2", "x3", "x4"))
    counts$source <- factor(counts$source, levels = c("Observed", "Simulated"))
    list(long = long, counts = counts)
}

#' Draw the observed and simulated channel histograms
#'
#' @param shown Bars and notes from \code{.displayChannelCounts}
#' @param group snp or non_snp
#' @return A ggplot object
#' @keywords internal
#' @noRd
.channelFitPlot <- function(shown, group) {
    plot <- ggplot2::ggplot(
        shown$counts,
        ggplot2::aes(x = value, y = fraction, fill = source)
    ) +
        ggplot2::geom_col(position = "identity", alpha = 0.45, width = 0.8) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 1)) +
        ggplot2::facet_wrap(~channel, scales = "free") +
        ggplot2::theme_bw() +
        ggplot2::labs(
            x = "Read count", y = "Fraction of sites", fill = NULL,
            title = paste(group, "channels")
        )
    if (is.null(shown$notes)) {
        return(plot)
    }
    plot + ggplot2::geom_text(
        data = shown$notes,
        ggplot2::aes(x = Inf, y = Inf, label = note),
        inherit.aes = FALSE,
        hjust = 1.05,
        vjust = 1.4,
        size = 3
    )
}

#' Compare observed channels with a sample from a fitted generator
#'
#' Compare observed nucleotide-channel histograms with a sample from a
#' fitted generator.
#'
#' @details
#' Channels are the reference count (\code{x1}) and the other three bases
#' sorted from largest to smallest (\code{x2}, \code{x3}, \code{x4}). Each
#' bar is the fraction of sites inside its own series, so a sample of size
#' \code{n} can be compared with a much larger observed class. A channel
#' that is a point mass at zero is one bar at zero.
#'
#' \code{n} is the number of sites sampled from the fit. It does not limit
#' the observed sites. The observed bars use every site of the selected
#' class.
#'
#' \code{xmax} is the upper limit of the read-count axis. \code{NULL} uses
#' the 99th percentile of each channel, so a few very deep sites do not set
#' the axis. \code{Inf} shows every count.
#' When most counts are positive but a bar at zero is much taller than the
#' rest, that share is printed on the panel and the bar is left off, so the
#' positive counts keep their height.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param target SNP positions as a \code{GRanges}
#' @param fit An \code{SNPSimFit} from \code{fitSimulation}
#' @param group \code{snp} or \code{non_snp}. Default value is \code{snp}
#' @param n Number of sites sampled from the fit. \code{NULL} uses the
#'     number of observed sites in the selected class
#' @param seed An optional seed for the random number generator. \code{NULL}
#'     does not reset the generator. The seed fixes the sample, so the same
#'     figure can be produced again
#' @param xmax Upper limit of the read-count axis. \code{NULL} uses the 99th
#'     percentile of each channel. \code{Inf} shows every count
#' @return A ggplot object, one panel per channel. The vertical axis is the
#'     fraction of sites in that series
#' @examples
#' set.seed(1)
#' n <- 40
#' sites <- data.frame(
#'     position = paste0("chr1:", seq_len(n)),
#'     reference = "A",
#'     A = c(rpois(15, 20), rpois(25, 30)),
#'     C = c(rpois(15, 12), rpois(25, 1)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' sites <- asSiteTable(sites)
#' labels <- SummarizedExperiment::rowRanges(sites)[1:15]
#' fit <- fitSimulation(sites, labels, minPositive = 5, verbose = FALSE)
#' plotChannelFit(sites, labels, fit, n = 40, seed = 2)
#' @export
plotChannelFit <- function(data, target, fit, group = c("snp", "non_snp"),
    n = NULL, seed = NULL, xmax = NULL) {
    group <- match.arg(group)
    if (!inherits(fit, "SNPSimFit")) {
        stop("fit must be an SNPSimFit from fitSimulation")
    }
    data <- .readPileup(data)
    target <- .readTarget(target)
    isSnp <- data$position %in% target$position
    observed <- if (group == "snp") {
        data[isSnp, , drop = FALSE]
    } else {
        data[!isSnp, , drop = FALSE]
    }
    if (nrow(observed) == 0L) {
        stop("The selected class has no rows")
    }
    if (is.null(n)) {
        n <- nrow(observed)
    }
    if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
        stop("n must be a positive number")
    }
    n <- as.integer(n)
    drawn <- if (group == "snp") {
        simulateSites(fit, nSnp = n, nNonSnp = 0L, seed = seed)
    } else {
        simulateSites(fit, nSnp = 0L, nNonSnp = n, seed = seed)
    }
    counted <- .channelFractions(observed, .readPileup(drawn$data))
    shown <- .displayChannelCounts(counted$counts, counted$long, xmax)
    .channelFitPlot(shown, group)
}

#' Counts kept on one law-fit panel
#'
#' @param x Observed channel counts
#' @param xmax NULL, Inf or a number
#' @return The integer grid, the kept positions and the zero note
#' @keywords internal
#' @noRd
.lawFitKeep <- function(x, xmax) {
    cap <- if (is.null(xmax)) {
        as.numeric(max(stats::quantile(x, 0.99, names = FALSE, type = 1), 0))
    } else if (is.infinite(xmax)) {
        max(x)
    } else {
        xmax
    }
    ks <- seq.int(0L, as.integer(floor(cap)))
    fraction <- as.integer(table(factor(x[x <= cap], levels = ks))) / length(x)
    zeroShare <- fraction[ks == 0]
    positiveHeight <- if (any(ks > 0)) max(fraction[ks > 0]) else 0
    dropZero <- length(zeroShare) == 1L && zeroShare > 0 &&
        zeroShare < 0.5 && zeroShare > 2 * positiveHeight
    occupied <- ks[fraction > 0]
    if (dropZero) {
        occupied <- occupied[occupied > 0]
    }
    start <- if (length(occupied) == 0L) 0 else min(occupied)
    keep <- ks >= start
    if (dropZero) {
        keep <- keep & ks > 0
    }
    list(
        ks = ks, keep = keep, fraction = fraction,
        dropZero = dropZero, zeroShare = zeroShare
    )
}

#' Bars, curves and the zero note for one channel
#'
#' @param x Observed counts
#' @param part AIC rows for this channel
#' @param channel Channel name
#' @param laws Laws to plot
#' @param xmax Axis cap
#' @return A list with bars, curves and note
#' @keywords internal
#' @noRd
.lawFitChannel <- function(x, part, channel, laws, xmax) {
    window <- .lawFitKeep(x, xmax)
    bars <- data.frame(
        channel = channel,
        k = window$ks[window$keep],
        fraction = window$fraction[window$keep],
        stringsAsFactors = FALSE
    )
    note <- NULL
    if (window$dropZero) {
        note <- data.frame(
            channel = channel,
            note = paste0("At 0: ", round(100 * window$zeroShare), "%"),
            stringsAsFactors = FALSE
        )
    }
    usable <- which(
        part$status %in% c("fitted", "constant", "moments") &
            part$law %in% laws
    )
    curves <- lapply(usable, function(i) {
        probability <- .lawPmf(
            window$ks, part$law[[i]], part$p1[[i]], part$p2[[i]],
            part$lower[[i]], part$zeroProb[[i]]
        )
        data.frame(
            channel = channel,
            law = part$law[[i]],
            k = window$ks[window$keep],
            probability = probability[window$keep],
            stringsAsFactors = FALSE
        )
    })
    list(bars = bars, curves = curves, note = note)
}

#' Bind the channel pieces of a law-fit figure
#'
#' @param counts Channel matrix
#' @param comparison LawComparison table
#' @param group snp or non_snp
#' @param channels Channels to plot
#' @param laws Laws to plot
#' @param xmax Axis cap
#' @return A list with bars, curves and notes
#' @keywords internal
#' @noRd
.lawFitSeries <- function(counts, comparison, group, channels, laws, xmax) {
    pieces <- lapply(channels, function(channel) {
        x <- as.numeric(counts[[channel]])
        part <- comparison[
            comparison$class == group & comparison$channel == channel, ,
            drop = FALSE
        ]
        if (nrow(part) == 0L || part$n[[1L]] != length(x)) {
            stop(
                "comparison has no ", group, " ", channel,
                " rows for this frequency table"
            )
        }
        .lawFitChannel(x, part, channel, laws, xmax)
    })
    names(pieces) <- channels
    bars <- do.call(rbind, lapply(pieces, function(piece) piece$bars))
    curves <- do.call(c, lapply(pieces, function(piece) piece$curves))
    curves <- if (length(curves) == 0L) NULL else do.call(rbind, curves)
    notes <- do.call(rbind, lapply(pieces, function(piece) piece$note))
    bars$channel <- factor(bars$channel, levels = channels)
    if (!is.null(curves) && nrow(curves) > 0L) {
        curves$law <- factor(curves$law, levels = intersect(laws, curves$law))
        curves$channel <- factor(curves$channel, levels = channels)
    } else {
        curves <- NULL
    }
    list(bars = bars, curves = curves, notes = notes)
}

#' Grey bars of a law-fit figure
#'
#' @param bars Observed fractions
#' @param title Panel title
#' @return A ggplot object
#' @keywords internal
#' @noRd
.lawFitBase <- function(bars, title) {
    ggplot2::ggplot() +
        ggplot2::geom_col(
            data = bars,
            ggplot2::aes(x = k, y = fraction),
            fill = "grey75", width = 0.8
        ) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 1)) +
        ggplot2::theme_bw() +
        ggplot2::labs(
            x = "Read count", y = "Fraction of sites", colour = NULL,
            title = title
        )
}

#' Law curves and the zero-share note
#'
#' @param plot ggplot object with the bars
#' @param curves Law probabilities, or NULL
#' @param notes Zero-share notes, or NULL
#' @param channels Channel names
#' @return A ggplot object
#' @keywords internal
#' @noRd
.lawFitLayers <- function(plot, curves, notes, channels) {
    colours <- c(
        gamma = "#000000",
        nbinom = "#1f4e79",
        weibull = "#c0392b",
        lognormal = "#1e7f4f",
        exponential = "#6c3483",
        normal = "#7f8c8d",
        poisson = "#d68910"
    )
    if (!is.null(curves)) {
        plot <- plot +
            ggplot2::geom_line(
                data = curves,
                ggplot2::aes(x = k, y = probability, colour = law, group = law),
                linewidth = 0.7
            ) +
            ggplot2::scale_colour_manual(
                values = colours, breaks = levels(curves$law)
            )
    }
    if (is.null(notes) || nrow(notes) == 0L) {
        return(plot)
    }
    notes$channel <- factor(notes$channel, levels = channels)
    plot + ggplot2::geom_text(
        data = notes,
        ggplot2::aes(x = Inf, y = Inf, label = note),
        inherit.aes = FALSE,
        hjust = 1.05,
        vjust = 1.4,
        size = 3
    )
}

#' Assemble one law-fit figure
#'
#' @param series Bars, curves and notes
#' @param channels Channel names
#' @param laws Law order
#' @param group snp or non_snp
#' @return A ggplot object
#' @keywords internal
#' @noRd
.lawFitPlot <- function(series, channels, laws, group) {
    classLabel <- if (group == "non_snp") "non-SNP" else "SNP"
    title <- if (length(channels) == 1L) {
        paste(classLabel, channels, sep = ", ")
    } else {
        paste(classLabel, "channels")
    }
    plot <- .lawFitBase(series$bars, title)
    if (length(channels) > 1L) {
        plot <- plot + ggplot2::facet_wrap(~channel, scales = "free")
    }
    .lawFitLayers(plot, series$curves, series$notes, channels)
}

#' Rows of one class, after checking that both classes exist
#'
#' @param data A frequency table
#' @param target SNP labels
#' @param group snp or non_snp
#' @return The rows of \code{group}
#' @keywords internal
#' @noRd
.lawFitClass <- function(data, target, group) {
    isSnp <- data$position %in% target$position
    if (!any(isSnp)) {
        stop("None of the target positions are present in the frequency table")
    }
    if (all(isSnp)) {
        stop("The frequency table has no non-SNP sites")
    }
    observed <- if (group == "snp") {
        data[isSnp, , drop = FALSE]
    } else {
        data[!isSnp, , drop = FALSE]
    }
    if (nrow(observed) == 0L) {
        stop("The selected class has no rows")
    }
    observed
}

#' Plot positive-count laws on an observed channel histogram
#'
#' Plot the probability of each fitted positive-count law on the histogram
#' of an observed channel.
#'
#' @details
#' Bars are the fraction of observed sites in the selected class.
#' Lines are the probability each fitted law assigns to that integer.
#' The probability is computed after the same truncation and rounding that
#' the generator uses when it samples a count.
#' The line is the fitted probability mass, rather than a second sample of
#' sites.
#'
#' \code{comparison} reuses a table from \code{compareLaws}. \code{NULL} fits
#' \code{laws} for the requested channels. \code{xmax = NULL} stops each
#' panel at the 99th percentile. A minority bar at zero is printed as a share
#' and left off the panel, because every law of a channel has that same zero
#' mass and the Akaike information criterion compares the positive counts.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param target SNP positions as a \code{GRanges}
#' @param laws Positive-count laws to plot. Default value is \code{"all"}. Names
#'     that are absent from \code{comparison} are skipped
#' @param group \code{snp} or \code{non_snp}. Default value is \code{non_snp}
#' @param channels Channel names. Default value is \code{x1}, \code{x2},
#'     \code{x3}
#'     and \code{x4}
#' @param comparison A \code{LawComparison} table from \code{compareLaws}.
#'     \code{NULL} fits \code{laws} itself
#' @param minPositive Minimum number of positive counts used when
#'     \code{comparison} is \code{NULL}. Default value is 30
#' @param lower Coverage floor used when \code{comparison} is \code{NULL}.
#'     \code{NULL} detects a floor
#' @param xmax Upper limit of the read-count axis. \code{NULL} uses the 99th
#'     percentile of each channel. \code{Inf} shows every count
#' @return A ggplot object. The vertical axis is the fraction of sites
#' @examples
#' set.seed(1)
#' n <- 40
#' sites <- data.frame(
#'     position = paste0("chr1:", seq_len(n)),
#'     reference = "A",
#'     A = c(rpois(15, 12), rpois(25, 30)),
#'     C = c(rpois(15, 8), rpois(25, 1)),
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' sites <- asSiteTable(sites)
#' labels <- SummarizedExperiment::rowRanges(sites)[1:15]
#' plotLawFit(
#'     sites, labels,
#'     laws = c("gamma", "poisson"),
#'     group = "non_snp", channels = "x1", minPositive = 5
#' )
#' @export
plotLawFit <- function(data, target, laws = "all",
    group = c("non_snp", "snp"),
    channels = c("x1", "x2", "x3", "x4"),
    comparison = NULL,
    minPositive = 30L,
    lower = NULL,
    xmax = NULL) {
    group <- match.arg(group)
    laws <- .matchLaws(laws)
    if (!is.character(channels) || length(channels) == 0L ||
        any(!channels %in% c("x1", "x2", "x3", "x4"))) {
        stop("channels must be chosen from x1, x2, x3 and x4")
    }
    channels <- unique(channels)
    if (!is.null(xmax) && (length(xmax) != 1L || is.na(xmax) ||
        (!is.finite(xmax) && xmax != Inf) || xmax < 0)) {
        stop("xmax must be NULL, Inf or a single non-negative number")
    }
    if (!is.null(comparison) && !inherits(comparison, "LawComparison")) {
        stop("comparison must be a table from compareLaws, or NULL")
    }
    table <- .readPileup(data)
    labels <- .readTarget(target)
    observed <- .lawFitClass(table, labels, group)
    if (is.null(comparison)) {
        comparison <- compareLaws(
            data, target,
            laws = laws, group = group,
            minPositive = minPositive, lower = lower
        )
    }
    counts <- as.data.frame(
        .extractChannels(observed),
        stringsAsFactors = FALSE
    )
    series <- .lawFitSeries(counts, comparison, group, channels, laws, xmax)
    .lawFitPlot(series, channels, laws, group)
}

#' Compare one base column under several noise models
#'
#' Compare one nucleotide column with a noisy copy from each requested
#' model.
#'
#' @details
#' \code{sigma} is the noise parameter, and its meaning depends on the
#' model, so the panels show the shape of each noise model. The same
#' \code{seed} is reused for every model. See \code{addNoise} for the
#' definition of each model.
#'
#' @param data A site table from \code{asSiteTable},
#'     \code{collectBasesPileup}, \code{simulateSites} or \code{callSites}
#' @param sigma A numeric vector of length 1 or 4. It sets the non-negative
#'     noise level. Default value is 0.1
#' @param types Noise models to plot. Default value is every name in
#'     \code{SUPPORTED_NOISE}
#' @param column Nucleotide column to plot. Default value is \code{A}
#' @param n Maximum number of sites drawn from the table. Default value is 5000.
#'     \code{NULL} uses every site
#' @param seed Optional seed, reused for every model so the comparison does
#'     not depend on the order of the random stream
#' @return A ggplot object, one panel per model
#' @examples
#' sites <- data.frame(
#'     position = paste0("chr1:", 1:20),
#'     reference = "A",
#'     A = 15L,
#'     C = 1L,
#'     G = 0L,
#'     T = 0L,
#'     stringsAsFactors = FALSE
#' )
#' plotNoise(asSiteTable(sites), sigma = 1, n = 20, seed = 1)
#' @export
plotNoise <- function(data, sigma = 0.1, types = SUPPORTED_NOISE,
    column = c("A", "C", "G", "T"),
    n = 5000L, seed = NULL) {
    column <- match.arg(column)
    if (!is.character(types) || length(types) == 0L) {
        stop("types must name one or more noise models")
    }
    unknown <- setdiff(types, SUPPORTED_NOISE)
    if (length(unknown) > 0L) {
        stop(
            "Unknown noise model: ", paste(unknown, collapse = ", "),
            ". Choose from: ", paste(SUPPORTED_NOISE, collapse = ", ")
        )
    }
    .readPileup(data)
    if (!is.null(n)) {
        if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
            stop("n must be a positive number or NULL")
        }
        if (nrow(data) > n) {
            data <- data[seq_len(as.integer(n)), ]
        }
    }
    original <- SummarizedExperiment::assay(data, column)[, 1L]
    pieces <- list(data.frame(
        type = "original",
        value = original,
        stringsAsFactors = FALSE
    ))
    for (kind in types) {
        noisy <- addNoise(data, sigma = sigma, type = kind, seed = seed)
        pieces[[length(pieces) + 1L]] <- data.frame(
            type = kind,
            value = SummarizedExperiment::assay(noisy, column)[, 1L],
            stringsAsFactors = FALSE
        )
    }
    long <- do.call(rbind, pieces)
    long$type <- factor(long$type, levels = c("original", types))
    ggplot2::ggplot(long, ggplot2::aes(x = value)) +
        ggplot2::geom_histogram(binwidth = 1) +
        ggplot2::facet_wrap(~type, scales = "free_y") +
        ggplot2::theme_bw() +
        ggplot2::labs(x = paste(column, "count"), y = "Sites")
}
