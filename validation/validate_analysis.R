# Independent execution of the analysis plan with the supplied CSV.
suppressPackageStartupMessages({library(sandwich); library(lmtest)})

root <- file.path(getwd(), "data")
raw <- read.csv(file.path(root, "diabetes.csv"), check.names = FALSE)
missing_before <- colSums(is.na(raw))
df <- raw
df$glyhb[is.na(df$glyhb)] <- median(raw$glyhb, na.rm = TRUE)
df$frame[is.na(df$frame)] <- names(sort(table(raw$frame), decreasing = TRUE))[1]
df$height[is.na(df$height)] <- mean(raw$height, na.rm = TRUE)
df$weight[is.na(df$weight)] <- median(raw$weight, na.rm = TRUE)
df$bmi <- df$weight * 0.45359237 / (df$height * 0.0254)^2
df$bmi_category <- cut(df$bmi, c(-Inf, 18.5, 25, 30, Inf), right = FALSE,
                       labels = c("Underweight", "Normal", "Overweight", "Obese"))

# Mean-impute the regression predictors exactly as the SAS program specifies.
for (x in c("chol", "hdl", "bp.1s")) df[[x]][is.na(df[[x]])] <- mean(raw[[x]], na.rm = TRUE)

numvars <- c("age", "stab.glu", "glyhb", "chol", "hdl", "ratio", "bmi")
summary_tab <- do.call(rbind, lapply(numvars, function(x) c(N=sum(!is.na(df[[x]])), Mean=mean(df[[x]],na.rm=TRUE), SD=sd(df[[x]],na.rm=TRUE), Median=median(df[[x]],na.rm=TRUE), Min=min(df[[x]],na.rm=TRUE), Max=max(df[[x]],na.rm=TRUE))))
rownames(summary_tab) <- numvars
gender <- aggregate(glyhb ~ gender, df, function(x) c(N=length(x), Mean=mean(x), Median=median(x), SD=sd(x)))
bmi_group <- aggregate(glyhb ~ bmi_category, df, function(x) c(N=length(x), Mean=mean(x), Median=median(x), SD=sd(x)))

female <- df$glyhb[df$gender == "female"]; male <- df$glyhb[df$gender == "male"]
test_gender <- t.test(female, male)
wil_gender <- wilcox.test(female, male, exact = FALSE)
kw <- kruskal.test(glyhb ~ bmi_category, df)
rho <- cor.test(df$bmi, df$glyhb, method = "spearman", exact = FALSE)

fit <- lm(glyhb ~ age + `stab.glu` + chol, data = df)
robust <- coeftest(fit, vcov. = vcovHC(fit, type = "HC3"))
bp <- bptest(fit)
cooks <- cooks.distance(fit); stud <- rstudent(fit)
flagged <- df[abs(stud) > 3 | cooks > 4/nrow(df), c("id", "age", "stab.glu", "chol", "glyhb")]
flagged$student_residual <- stud[abs(stud) > 3 | cooks > 4/nrow(df)]
flagged$cooks_d <- cooks[abs(stud) > 3 | cooks > 4/nrow(df)]
mae <- mean(abs(resid(fit))); rmse <- sqrt(mean(resid(fit)^2))

write.csv(round(summary_tab, 3), file.path(root, "analysis_numeric_summary.csv"))
write.csv(gender, file.path(root, "analysis_gender_glyhb.csv"), row.names = FALSE)
write.csv(bmi_group, file.path(root, "analysis_bmi_glyhb.csv"), row.names = FALSE)

out <- c(
  sprintf("N=%d; variables=%d", nrow(df), ncol(raw)),
  sprintf("Imputation: GlyHb median=%.2f; frame mode=%s; height mean=%.2f; weight median=%.2f", median(raw$glyhb, na.rm=TRUE), names(sort(table(raw$frame),decreasing=TRUE))[1], mean(raw$height,na.rm=TRUE), median(raw$weight,na.rm=TRUE)),
  paste("Missing raw:", paste(names(missing_before[missing_before > 0]), missing_before[missing_before > 0], sep="=", collapse="; ")),
  "NUMERIC SUMMARY", capture.output(print(round(summary_tab, 2))),
  "GENDER GLYHB", capture.output(print(gender)),
  "BMI GLYHB", capture.output(print(bmi_group)),
  sprintf("Gender: Welch p=%.4g; Wilcoxon p=%.4g", test_gender$p.value, wil_gender$p.value),
  sprintf("BMI groups: Kruskal-Wallis p=%.4g", kw$p.value),
  sprintf("BMI-GlyHb: Spearman rho=%.3f, p=%.4g", rho$estimate, rho$p.value),
  "HC3 REGRESSION", capture.output(print(robust)),
  sprintf("R2=%.3f; adjusted R2=%.3f; MAE=%.3f; RMSE=%.3f", summary(fit)$r.squared, summary(fit)$adj.r.squared, mae, rmse),
  sprintf("Breusch-Pagan p=%.4g", bp$p.value),
  "FLAGGED", capture.output(print(flagged))
)
writeLines(out, file.path(root, "validated_analysis_output.txt"))
