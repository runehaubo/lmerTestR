library(lmerTest)

if("autoscale" %in% names(formals(lme4::lmerControl))) {
  data("sleepstudy", package="lme4")
  set.seed(1)
  sleepstudy$predictor <- runif(nrow(sleepstudy), 1e6, 1e7)
  scaled_control <- lme4::lmerControl(autoscale=TRUE)
  unscaled_control <- lme4::lmerControl(check.scaleX="ignore")
  same <- function(x, y) isTRUE(all.equal(x, y, tolerance=1e-4))
  contrast <- rbind(c(0, 1e6, 0), c(0, 0, 1))

  for(reml in c(TRUE, FALSE)) {
    fit <- lmer(Reaction ~ predictor + Days + (Days | Subject),
                data=sleepstudy, REML=reml, control=unscaled_control)
    scaled <- lmer(Reaction ~ predictor + Days + (Days | Subject),
                   data=sleepstudy, REML=reml, control=scaled_control)
    scaled_lme4 <- lme4::lmer(Reaction ~ predictor + Days + (Days | Subject),
                              data=sleepstudy, REML=reml, control=scaled_control)
    coef_reference <- coef(summary(fit))
    stopifnot(
      same(coef(summary(scaled)), coef_reference),
      same(coef(summary(as_lmerModLmerTest(scaled_lme4))), coef_reference),
      same(contest1D(scaled, c(1, 5e6, 4), rhs=290, confint=TRUE),
           contest1D(fit, c(1, 5e6, 4), rhs=290, confint=TRUE)),
      same(contestMD(scaled, contrast), contestMD(fit, contrast)),
      same(anova(scaled), anova(fit))
    )
    if(reml && requireNamespace("pbkrtest", quietly=TRUE)) {
      tools::assertError(summary(scaled, ddf="Kenward-Roger"))
      tools::assertError(contestMD(scaled, contrast, ddf="Kenward-Roger"))
    }
  }

  fit <- lmer(Reaction ~ Days + (Days | Subject), data=sleepstudy,
              control=unscaled_control)
  scaled <- lmer(Reaction ~ Days + (Days | Subject), data=sleepstudy,
                 control=scaled_control)
  stopifnot(same(coef(summary(scaled)), coef(summary(fit))))
}
