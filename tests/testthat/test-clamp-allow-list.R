## A min, max, clamp or abs on a computed value puts a kink in whatever reads
## it, and a kink in a rate misleads the step-size controller and breaks every
## derivative taken through it (plant-meta's governance/model-robustness.md,
## "Smooth, not stepped"; agents.md, section 13). This file reads the headers
## that hold the rates, the models' and the community's, and fails on any such
## call that clamp-allow-list.tsv does not list with its reason.
##
## The list is the calls that exist, each with what it is. Being listed is not
## an endorsement: several are kinks in a rate that nothing counts, and say so.
##
## What it cannot see: a bound written as an `if` or a conditional expression,
## and phylloptim's leaf, which is another repository's code.

## Each such call in the rate headers, one row per line of code that holds one:
## the file, its line number and the line with comments and spacing removed.
rate_code_clamps <- function(root = system.file("include", "plant",
                                                package = "plant",
                                                mustWork = TRUE)) {
  files <- sort(list.files(file.path(root, c("models", "community")),
                           pattern = "\\.h$", full.names = TRUE))
  found <- lapply(files, function(path) {
    code <- clamp_code_lines(readLines(path, warn = FALSE, encoding = "UTF-8"))
    hit <- which(is_clamp_call(code))
    file <- paste(basename(dirname(path)), basename(path), sep = "/")
    data.frame(file = rep(file, length(hit)), line = hit, code = code[hit])
  })
  do.call(rbind, found)
}

## Lines of C++ without their comments and string literals, single-spaced, so a
## call is matched as code and an entry survives a change of indentation.
## Strings and both kinds of comment are found in one pass, whichever opens
## first, so a marker inside another is not read as one. A block comment keeps
## its line breaks, so the line numbers stay the file's.
clamp_code_lines <- function(lines) {
  text <- paste(lines, collapse = "\n")
  token <- "\"(?:[^\"\\\\\n]|\\\\.)*\"|//[^\n]*|(?s:/\\*.*?\\*/)"
  found <- gregexpr(token, text, perl = TRUE)
  regmatches(text, found) <- lapply(regmatches(text, found), function(tokens) {
    ifelse(startsWith(tokens, "\""), "\"\"", gsub("[^\n]", "", tokens))
  })
  code <- strsplit(paste0(text, "\n"), "\n", fixed = TRUE)[[1]]
  gsub("\\s+", " ", trimws(code))
}

## A call of min, max, clamp, abs or fdim, with an f prefix or not, in any
## namespace: std::max, util::clamp and a bare max after a using-declaration
## alike. A member (x.max(), p->max(), numeric_limits<double>::max()) and a
## longer name (smooth_min, height_max) are other things.
is_clamp_call <- function(code) {
  grepl(paste0("(?<![\\w.])(?<!->)(?<!>::)(?:\\w+::)*",
               "(?:f?min|f?max|clamp|f?abs|fdim)",
               "\\s*(?:<[\\w:<>,\\s*]*>)?\\s*\\("), code, perl = TRUE)
}

read_clamp_allow_list <- function() {
  utils::read.delim(test_path("clamp-allow-list.tsv"), quote = "",
                    comment.char = "", stringsAsFactors = FALSE)
}

test_that("the scan finds a clamp and leaves what only looks like one", {
  sample <- c(
    "  const S t = max(theta, S(0.0));",
    "x = std::min(a, b); // capped",
    "y = std::max<size_t>(1, n);",
    "n = std::max<std::vector<double>::size_type>(1, m);",
    "z = fabs(v) + std::clamp(w, 0.0, 1.0);",
    "time += util::clamp(dt, lo, hi);",
    "q = ::std::max(a, b) + odelia::util::max(c, d);",
    "if (a>max(b, c)) d = std::fdim(a, b);",
    "const double top = spline.max();",
    "const double low = spline->min();",
    "h = std::numeric_limits<double>::min();",
    "r = smooth_min(a, b) + height_max(c);",
    "// the max(a, b) of a comment",
    "/* the max(a, b) of a block comment,",
    "   which runs on to min(c, d) */ double e = 0.0;",
    "util::stop(\"max(a, b) in a message\");",
    "// a comment that opens /* nothing",
    "using std::max; // and so hides nothing below",
    "d = std::max(a, b); /* seen */")
  expect_identical(is_clamp_call(clamp_code_lines(sample)),
                   rep(c(TRUE, FALSE, TRUE), c(8, 10, 1)))
  expect_length(clamp_code_lines(sample), length(sample))
})

test_that("every clamp in rate code is on the allow-list, with its reason", {
  found <- rate_code_clamps()
  allowed <- read_clamp_allow_list()
  expect_true(all(nzchar(trimws(allowed$reason))))
  key <- function(x) paste(x$file, x$code, sep = "\t")
  expect_identical(anyDuplicated(key(allowed)), 0L)

  n_found <- table(key(found))
  n_allowed <- stats::setNames(allowed$n, key(allowed))
  over <- names(n_found)[n_found > ifelse(names(n_found) %in% names(n_allowed),
                                          n_allowed[names(n_found)], 0L)]
  new <- found[key(found) %in% over, , drop = FALSE]
  expect_identical(
    nrow(new), 0L,
    info = paste0(
      "A min, max, clamp or abs in rate code that the allow-list does not ",
      "have (or has fewer of):\n",
      paste(sprintf("  %s:%d  %s", new$file, new$line, new$code),
            collapse = "\n"),
      "\nA clamp on a computed value is a kink in a rate. Use a smooth form, ",
      "or let the bound follow from the functional form (plant-meta, ",
      "governance/model-robustness.md). If it has to stay, list it in ",
      "tests/testthat/clamp-allow-list.tsv with its reason, and count it as ",
      "a clamp site (plant/gradients/clamp_sites.h) where a rate reads it."))

  counted <- ifelse(names(n_allowed) %in% names(n_found),
                    n_found[names(n_allowed)], 0L)
  stale <- allowed[n_allowed > counted, , drop = FALSE]
  expect_identical(
    nrow(stale), 0L,
    info = paste0(
      "clamp-allow-list.tsv lists a call the code no longer has (or has ",
      "fewer of). Remove it, or correct its text or count:\n",
      paste(sprintf("  %s  %s", stale$file, stale$code), collapse = "\n")))
})
