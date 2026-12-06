# Read a rectangular block from a large CSV file

Reads a contiguous rectangular block of rows and columns from a numeric
CSV file with base R's [`scan`](https://rdrr.io/r/base/scan.html),
storing only the requested columns. Useful for processing big data in
chunks without loading the entire file into memory.

## Usage

``` r
read_big_csv_quick(filename, rows = c(1, Inf), cols = c(1, Inf), header = TRUE)
```

## Arguments

- filename:

  Character. Path to the CSV file.

- rows:

  Integer vector of length 2 giving the first and last row indices to
  read (1-based, excluding the header row if `header = TRUE`). Use
  `c(1, Inf)` to read all rows. Defaults to `c(1, Inf)`.

- cols:

  Integer vector of length 2 giving the first and last column indices to
  read; a last index of `Inf` means the last column. Use `c(1, Inf)` to
  read all columns. Defaults to `c(1, Inf)`.

- header:

  Logical. Whether the file has a header row. Defaults to `TRUE`.

## Value

A data frame of the requested block, with numeric columns named `X`
followed by their index in the file. (Versions before 1.2.1 returned a
tibble.)

## Examples

``` r
f <- file.path(tempdir(), "big.csv")
write.csv(matrix(1:20, 5, 4), f, row.names = FALSE)
read_big_csv_quick(f, rows = c(2, 4), cols = c(2, 3))
#>   X2 X3
#> 1  7 12
#> 2  8 13
#> 3  9 14
unlink(f)
```
