test_that("double-double enclosures contain the exact value and are much narrower than a double", {

  # References computed with mpmath at 80 digits
  # (C:/Users/fbart/.codex/math-tools/.venv/Scripts/python.exe -I), each as
  # three doubles hi + mid + lo whose sum is within 2^-155 relative of the
  # exact value; the arguments are the doubles written (0.3 is the double
  # nearest to 0.3). An enclosure contains the reference exactly (compared as
  # exact expansions) and its radius is below 2^-90 of the value.
  references <- list(
    "log(3)"                 = c(0x1.193ea7aad030bp+0, -0x1.a256f99caabebp-54, -0x1.20d2907aef499p-110),
    "log(0.3)"               = c(-0x1.34378fcbda721p+0, 0x1.9c1404e27f13dp-54, 0x1.1b2ea59bab641p-112),
    "log(1e80)"              = c(0x1.7069e2aa2aa5bp+7, -0x1.c6ac55ad86690p-49, 0x1.9a48453ef2ad1p-106),
    "exp(0.5)"               = c(0x1.a61298e1e069cp+0, -0x1.b4690082a4906p-55, -0x1.80c9c135c1d28p-109),
    "exp(-100.25)"           = c(0x1.4acd31e167ebbp-145, -0x1.1e6a6d01602c6p-200, -0x1.9bc4f78c8afc0p-255),
    "exp(log(7)/2)"          = c(0x1.52a7fa9d2f8e9p+1, 0x1.fed4d44a38d2cp-53, -0x1.64fae675a5118p-107),
    "sqrt(2)"                = c(0x1.6a09e667f3bcdp+0, -0x1.bdd3413b26456p-54, 0x1.57d3e3adec175p-108),
    "1.7^3"                  = c(0x1.3a6e978d4fdf3p+2, 0x1.1d2f1a9fbe76dp-52, -0x1.020c49ba5e354p-106),
    "0.3^-2"                 = c(0x1.638e38e38e38fp+3, -0x1.425ed097b425ep-51, -0x1.684bda12f684bp-105),
    "1/3"                    = c(0x1.5555555555555p-2, 0x1.5555555555555p-56, 0x1.5555555555555p-110),
    "0.2+0.7*log(9)"         = c(0x1.bcf1512256aa8p+0, 0x1.3c43189aeb9fcp-57, 0x1.c20bb349eb87bp-111),
    "log(3)^2"               = c(0x1.34fa9b6aa1980p+0, -0x1.b3b3cfdcc3b57p-54, 0x1.4ad3a88c337d3p-108),
    "(0.1+0.7*1.7)^2"        = c(0x1.aa027525460a9p+0, 0x1.c1f212d773192p-55, 0x1.016f0068db8bap-109),
    "exp(0.25-1.5*log(2.5))" = c(0x1.4ca1b38382186p-2, 0x1.bc2b5af34aefdp-56, 0x1.c27faea894c4ap-110)
  )
  number <- .prior_dd_number
  transform <- .prior_dd_transform
  enclosures <- list(
    "log(3)"                 = .prior_dd_log(number(3)),
    "log(0.3)"               = .prior_dd_log(number(.3)),
    "log(1e80)"              = .prior_dd_log(number(1e80)),
    "exp(0.5)"               = .prior_dd_exp(number(.5)),
    "exp(-100.25)"           = .prior_dd_exp(number(-100.25)),
    "exp(log(7)/2)"          = transform(number(1), "exp_lin", list(a = 0x1.f2272ae325a57p-1, b = 1 / 2)),
    "sqrt(2)"                = .prior_dd_sqrt(number(2)),
    "1.7^3"                  = .prior_dd_power(number(1.7), 3),
    "0.3^-2"                 = .prior_dd_power(number(.3), -2),
    "1/3"                    = .prior_dd_divide_integer(number(1), 3),
    "0.2+0.7*log(9)"         = transform(.prior_dd_log(number(9)), "lin", list(a = .2, b = .7)),
    "log(3)^2"               = transform(.prior_dd_log(number(3)), "exp_lin", list(a = 0, b = 2)),
    "(0.1+0.7*1.7)^2"        = transform(transform(number(1.7), "lin", list(a = .1, b = .7)), "exp_lin",
                                         list(a = 0, b = 2)),
    "exp(0.25-1.5*log(2.5))" = transform(number(2.5), "exp_lin", list(a = .25, b = -1.5))
  )
  sign_of <- function(expansion) if(length(expansion) == 0L) 0 else sign(expansion[length(expansion)])
  for(name in names(references)){
    # smallest term first, as the expansions are
    reference <- rev(references[[name]])
    enclosure <- enclosures[[name]]
    expect_false(is.null(enclosure), label = name)
    ends <- .prior_dd_ends(enclosure)
    expect_gte(sign_of(.prior_exact_expansion_sum(reference, -ends[[1L]])), 0, label = name)
    expect_lte(sign_of(.prior_exact_expansion_sum(reference, -ends[[2L]])), 0, label = name)
    expect_lt(enclosure$radius, 2^-90 * abs(reference[3L]), label = name)
  }

  # exact results have radius 0: sqrt(0.3^2) is the double 0.3, log(1) = 0,
  # exp(0) = 1, and exact sums and products of doubles
  root <- transform(transform(number(.3), "lin", list(a = 0, b = .3)), "exp_lin", list(a = 0, b = 1 / 2))
  expect_identical(root$terms, .3)
  expect_identical(root$radius, 0)
  expect_identical(.prior_dd_log(number(1))$terms, numeric())
  expect_identical(.prior_dd_log(number(1))$radius, 0)
  expect_identical(.prior_dd_exp(.prior_dd(numeric()))$terms, 1)
  expect_identical(.prior_dd_add(number(1), number(2^-60))$radius, 0)

  # an enclosure with a radius propagates it: log over [1.5 - 2^-70, 1.5 + 2^-70]
  # contains both log(1.5 -+ 2^-70) (mpmath:
  # log(1.5) -+ 2^-70 / 1.5 to first order, radius between 2^-70 / 1.5 and 2^-69)
  wide <- .prior_dd_log(list(terms = 1.5, radius = 2^-70))
  expect_gt(wide$radius, 2^-70 / 1.5)
  expect_lt(wide$radius, 2^-69)

  # outside the range of exact products no enclosure is made
  expect_null(.prior_dd_number(2^400))
  expect_null(.prior_dd_sqrt(number(-2)))
  expect_null(.prior_dd_log(number(-1)))
})
