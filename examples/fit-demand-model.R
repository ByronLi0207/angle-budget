# Fit the bundled synthetic grocery data and save the training recipe.
features <- c("lag_sales_packs", "price_cad", "endcap_days", "store_traffic_k")
training <- read.csv("examples/model-training.csv")
center <- colMeans(training[features])
scale <- vapply(training[features], sd, 0)
for (name in features) {
  training[[name]] <- (training[[name]] - center[[name]]) / scale[[name]]
}
training$category <- factor(training$category)
fit <- lm(sales_packs ~ lag_sales_packs + price_cad + endcap_days +
            store_traffic_k + planned_promo + category, data = training)

saveRDS(fit, "demand-fit.rds")
preprocessing <- data.frame(column = features, center = sprintf("%.17g", center),
                            scale = sprintf("%.17g", scale),
                            unit = c("packs", "CAD", "days", "thousands of visits"))
write.table(preprocessing, "demand-preprocessing.csv", sep = ",", row.names = FALSE,
            quote = c(1L, 4L), fileEncoding = "UTF-8")
