context("metadata validity")

test_that("metadata is valid",
{
    skip_if_not_installed("AnnotationHubData")
    expect_type(AnnotationHubData::makeAnnotationHubMetadata("metadata.csv"), "list")
})
