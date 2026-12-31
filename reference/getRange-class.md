# Reference Class for `get_range()` Results

Stores the original arguments used to build a range map and the
resulting spatial output.

## Usage

``` r
# S4 method for class 'getRange'
show(object)
```

## Arguments

- object:

  A `getRange` object.

## Value

A generator object of reference class `"getRange"`, used to instantiate
objects with three fields: `init.args` (the original arguments used to
build the range map), `rangeOutput` (the resulting spatial output) and
`diagnostics` (a short summary of what
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
did; `NULL` for objects of gbif.range \< 2.0.0). Printing an object
(typing its name) shows a short summary: species and strategy, locations
used / outside / isolated, the number of ecoregions and the output type.
The fields themselves are unchanged.
