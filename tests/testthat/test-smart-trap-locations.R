# Smart-trap positions come from the curated location table alone, because the positions sent with the events
# are placeholders for the newer devices. Pins the label that a device's names share, the choice of rows for the
# traps of the model, and the warning for a trap without a position.

test_that("smart_trap_label() drops the site in parentheses and repeated spaces", {
  expect_equal(
    smart_trap_label(c("ASPB 6 (Zoo 4x4)", "ASPB 6", "ASPB 7  (Pedralbes 4x4)", "ASPB-025", " ASPB 1 (Sant Andreu) ")),
    c("ASPB 6", "ASPB 6", "ASPB 7", "ASPB-025", "ASPB 1"))
})

test_that("smart_trap_site_positions() returns the table's rows for the traps asked for, and only valid positions", {
  loc <- data.frame(name = c("ASPB 1 (Sant Andreu)", "ASPB 4 (Palau Albeniz)", "ASPB 4 (Palau Albeniz)", "ASPB-025", "ASPB-099"),
                    lat = c(41.43, 41.41, 41.37, 41.43, NA), lon = c(2.19, 2.15, 2.16, 2.19, 2.10))
  expect_equal(nrow(smart_trap_site_positions(loc)), 4L)                 # the row without a latitude is dropped
  p <- smart_trap_site_positions(loc, c("ASPB 4", "ASPB-025"))
  expect_equal(nrow(p), 3L)                                              # a trap that was moved has two rows
  expect_setequal(p$lat, c(41.41, 41.37, 41.43))
  expect_named(p, c("lng", "lat"))
})

test_that("smart_trap_site_positions() warns for a trap of the model that has no position, and draws the others", {
  loc <- data.frame(name = c("ASPB 1 (Sant Andreu)", "ASPB-025"), lat = c(41.43, 41.43), lon = c(2.19, 2.19))
  expect_warning(q <- smart_trap_site_positions(loc, c("ASPB 1", "ASPB 6", "ASPB 6 (Zoo 4x4)")), "ASPB 6")
  expect_equal(nrow(q), 1L)
  expect_equal(nrow(smart_trap_site_positions(NULL, "ASPB 1")), 0L)
  expect_equal(nrow(smart_trap_site_positions(loc[0, ], "ASPB 1")), 0L)
})
