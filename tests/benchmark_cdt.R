# Run with Rscript tests/benchmark_cdt.R OUTPUT_DIR CDT_SOURCE_DIR
# CDT_SOURCE_DIR must be an unmodified CDT checkout at d3ba595fd51dccae44e29fa3fbb1357c3d69c0ad.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2, requireNamespace("matrixStats", quietly = TRUE))
cdt_env <- new.env(parent = globalenv())
for (file in c("cdtAggregation1_functions.R", "cdtRegression_functions.R", "cdtCLIMDEX_functions.R")) {
    sys.source(file.path(args[2], "R", file), envir = cdt_env)
}

raw <- read.csv(file.path(args[1], "cdt_fixture_daily.csv"), na.strings = "")
annual_station <- function(station) {
    tab <- raw[raw$station == station, ]
    year <- as.integer(substr(tab$date, 1, 4))
    row_groups <- split(seq_len(nrow(tab)), year)
    years <- as.integer(names(row_groups))
    north_south <- list(index.N = list(index = row_groups, full = seq_along(years)))
    dims <- list(y.nrow = length(years), ncol = 1)
    # Annual indices are the benchmark. Set CDT's independent trend-fit limit above the series length.
    trend <- list(year = years, min.year = length(years) + 1)
    aggr <- function(x, op, min_frac = 0.95, cmp = ">", threshold = 0) {
        cdt_env$climdex_aggr.fun(matrix(x, ncol = 1), FALSE, dims,
                                list(min.frac = min_frac, aggr.fun = op, opr.fun = cmp, opr.thres = threshold),
                                trend, north_south)$year[, 1]
    }
    rain <- tab$PCP
    wet <- rain
    wet[which(wet < 1)] <- NA
    tx <- tab$Tmax
    tn <- tab$Tmin
    # Follow the station-mode calls in cdtCLIMDEX_RR_Procs.R and cdtCLIMDEX_TT_Procs.R.
    rain_total <- rain
    rain_total[rain_total < 1 & is.na(rain_total)] <- 0
    total <- aggr(rain_total, "sum")
    sdii <- aggr(wet, "mean", min_frac = 0.01)
    sdii[is.na(total)] <- NA
    wet_q <- as.numeric(matrixStats::colQuantiles(matrix(wet, ncol = 1), probs = c(.95, .99), na.rm = TRUE, type = 8))
    index_values <- list(
        PRCPTOT = total, SDII = sdii, Rx1day = aggr(rain, "max"),
        R10mm = aggr(rain, "count", cmp = ">=", threshold = 10),
        R20mm = aggr(rain, "count", cmp = ">=", threshold = 20),
        R25mm = aggr(rain, "count", cmp = ">=", threshold = 25),
        CDD = aggr(rain, "count.rle.max", cmp = "<", threshold = 1),
        CWD = aggr(rain, "count.rle.max", cmp = ">=", threshold = 1),
        R95pTOT = aggr(replace(rain, which(rain < wet_q[1]), 0), "sum"),
        R99pTOT = aggr(replace(rain, which(rain < wet_q[2]), 0), "sum"),
        TXx = aggr(tx, "max"), TXn = aggr(tx, "min"),
        TNx = aggr(tn, "max"), TNn = aggr(tn, "min"), DTR = aggr(tx - tn, "mean"),
        SU = aggr(tx, "count", cmp = ">", threshold = 25), ID = aggr(tx, "count", cmp = "<"),
        TR = aggr(tn, "count", cmp = ">", threshold = 20), FD = aggr(tn, "count", cmp = "<")
    )
    do.call(rbind, lapply(names(index_values), function(key) {
        data.frame(index = key, year = years, station = station, cdt_value = index_values[[key]])
    }))
}
reference <- do.call(rbind, lapply(unique(raw$station), annual_station))
write.csv(reference, file.path(args[1], "cdt_reference_annual.csv"), row.names = FALSE, na = "")
