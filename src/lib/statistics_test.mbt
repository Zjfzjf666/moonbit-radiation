// Statistics and histogram regression tests.

///|
test "online statistics match closed form" {
  let stats = OnlineStatistics::new()
  stats.add(1.0)
  stats.add(2.0)
  stats.add(3.0)
  stats.add(4.0)
  assert_true(stats.count() == 4)
  assert_close(stats.mean(), 2.5, 1.0e-12)
  assert_close(stats.variance(), 1.6666666666666667, 1.0e-12)
  assert_close(stats.standard_deviation(), 1.2909944487358056, 1.0e-12)
  assert_close(stats.min(), 1.0, 1.0e-12)
  assert_close(stats.max(), 4.0, 1.0e-12)
  assert_true(stats.confidence_interval().lower_95 < 2.5)
  assert_true(stats.confidence_interval().upper_95 > 2.5)
}

///|
test "empty and singleton statistics are finite" {
  let empty = OnlineStatistics::new()
  assert_true(empty.count() == 0)
  assert_close(empty.mean(), 0.0, 1.0e-12)
  assert_close(empty.variance(), 0.0, 1.0e-12)
  assert_close(empty.standard_error(), 0.0, 1.0e-12)
  let singleton = statistics_of([5.0])
  assert_close(singleton.mean(), 5.0, 1.0e-12)
  assert_close(singleton.variance(), 0.0, 1.0e-12)
  let nan_sample = statistics_of([1.0, 0.0 / 0.0])
  assert_true(nan_sample.count() == 1)
}

///|
test "statistics merge is associative for ordinary data" {
  let first = statistics_of([1.0, 2.0])
  let second = statistics_of([3.0, 4.0])
  let merged = OnlineStatistics::new()
  merged.merge(first)
  merged.merge(second)
  let direct = statistics_of([1.0, 2.0, 3.0, 4.0])
  assert_true(merged.count() == direct.count())
  assert_close(merged.mean(), direct.mean(), 1.0e-12)
  assert_close(merged.variance(), direct.variance(), 1.0e-12)
  assert_close(merged.min(), direct.min(), 1.0e-12)
  assert_close(merged.max(), direct.max(), 1.0e-12)
}

///|
test "batch confidence interval handles one and many batches" {
  let one = confidence_from_batches([0.25])
  assert_true(one.samples == 1)
  assert_close(one.standard_error, 0.0, 1.0e-12)
  let many = confidence_from_batches([0.1, 0.2, 0.3, 0.4])
  assert_close(many.mean, 0.25, 1.0e-12)
  assert_true(many.standard_error > 0.0)
  assert_true(many.lower_95 < many.mean && many.mean < many.upper_95)
}

///|
test "histogram classifies boundaries exactly" {
  let histogram = Histogram::new(0.0, 1.0, 4)
  histogram.add(-0.1)
  histogram.add(0.0)
  histogram.add(0.249999)
  histogram.add(0.25)
  histogram.add(0.5)
  histogram.add(0.75)
  histogram.add(0.999999)
  histogram.add(1.0)
  assert_true(histogram.total() == 8)
  assert_true(histogram.count_at(0) == 2)
  assert_true(histogram.count_at(1) == 1)
  assert_true(histogram.count_at(2) == 1)
  assert_true(histogram.count_at(3) == 2)
  assert_true(histogram.mode().0 == 0)
  assert_close(histogram.center_at(0), 0.125, 1.0e-12)
  assert_close(histogram.probability_at(0), 0.25, 1.0e-12)
}

///|
test "histogram arrays and invalid dimensions are safe" {
  let histogram = Histogram::new(2.0, 1.0, 0)
  histogram.add_array([0.0, 1.0, 2.0, 3.0, 4.0])
  assert_true(histogram.bins() == 1)
  assert_true(histogram.total() == 5)
  assert_true(histogram.count_at(-1) == 0)
  assert_true(histogram.count_at(99) == 0)
  let mode = histogram.mode()
  assert_true(mode.0 >= 0)
  assert_true(mode.1 > 0)
}

///|
test "probability helpers clamp and avoid division errors" {
  assert_close(clamp_probability(-1.0), 0.0, 1.0e-12)
  assert_close(clamp_probability(2.0), 1.0, 1.0e-12)
  assert_close(clamp_probability(0.25), 0.25, 1.0e-12)
  assert_close(safe_ratio(1.0, 0.0), 0.0, 1.0e-12)
  assert_close(safe_ratio(3.0, 2.0), 1.5, 1.0e-12)
}
