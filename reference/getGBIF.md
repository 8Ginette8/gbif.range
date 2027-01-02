# Constructor for `getGBIF` Objects

Wrap a data frame in the `getGBIF` class used by downstream functions in
the package.

## Usage

``` r
getGBIF(df)

# S3 method for class 'getGBIF'
print(x, ...)
```

## Arguments

- df:

  A data frame containing GBIF occurrence records.

- x:

  A `getGBIF` object.

- ...:

  Passed to the `data.frame` print method.

## Value

An object of class `c("getGBIF", "data.frame")`. Printed with no
records, it shows one line with the reason (e.g. missing GBIF
credentials) instead of its empty columns.
