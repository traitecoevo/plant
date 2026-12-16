# Sequence in log space

Sequence in log space

## Usage

``` r
seq_log(from, to, length.out)

seq_log_range(r, length.out)

seq_range(r, length.out)
```

## Arguments

- from:

  Starting point

- to:

  Ending point

- length.out:

  Number of points to generate

- r:

  range (i.e., c(from, to)

## Details

Unlike the billions of options for `seq`, only `length.out` is supported
here, and both `from` and `to` must be provided. For completeness,
`seq_range` generates a range in non-log space.

## Author

Rich FitzJohn
