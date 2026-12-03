results <- read.csv(
  "results/matches.csv",
  stringsAsFactors = FALSE
)

results$correct <- as.integer(results$outcome == "correct")
results$incorrect <- as.integer(results$outcome == "incorrect")
results$uncertain <- as.integer(results$outcome == "uncertain")

summary_table <- aggregate(
  cbind(correct, incorrect, uncertain) ~ condition + length,
  data = results,
  FUN = sum
)

summary_table$total <- (
  summary_table$correct +
  summary_table$incorrect +
  summary_table$uncertain
)

summary_table$correct_percent <- (
  100 * summary_table$correct / summary_table$total
)

summary_table$incorrect_percent <- (
  100 * summary_table$incorrect / summary_table$total
)

summary_table$uncertain_percent <- (
  100 * summary_table$uncertain / summary_table$total
)

write.csv(
  summary_table,
  "results/summary.csv",
  row.names = FALSE
)

print(summary_table)

# Graph 1: correct, incorrect, and uncertain outcomes.

png(
  "figures/identification_outcomes.png",
  width = 1400,
  height = 750,
  res = 150
)

par(
  mfrow = c(1, 2),
  mar = c(5, 5, 4, 1)
)

colors <- c("#2E7D6B", "#C85C54", "#6E7F9B")

for (condition_name in c("present", "missing")) {

  part <- summary_table[
    summary_table$condition == condition_name,
  ]

  part <- part[order(part$length), ]

  values <- rbind(
    part$correct_percent,
    part$incorrect_percent,
    part$uncertain_percent
  )

  title <- if (condition_name == "present") {
    "True species represented"
  } else {
    "True species omitted"
  }

  barplot(
    values,
    beside = TRUE,
    names.arg = part$length,
    col = colors,
    ylim = c(0, 100),
    main = title,
    xlab = "DNA fragment length (bases)",
    ylab = "Percentage of trials",
    legend.text = c("Correct", "Incorrect", "Uncertain"),
    args.legend = list(
      x = "top",
      horiz = TRUE,
      bty = "n",
      cex = 0.75
    )
  )
}

dev.off()
