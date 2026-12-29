/*======================================================================
  DIABETES CLINICAL DATA ANALYSIS - FINAL STEPWISE SAS PROGRAM
  Outcome       : glyhb
  Final model   : glyhb = age + stab.glu + chol
  Purpose       : End-to-end data QC, exploratory analysis, modelling,
                  diagnostics, robust inference, sensitivity and prediction

  NOTE:
  - Repeated procedures from the original working program have been removed.
  - Established analysis decisions are retained: glyhb=4.84, frame="medium",
    height=66.02, weight=172.50 for the corresponding missing values.
  - HC3 robust standard errors are used for the final inferential model.
======================================================================*/

/* Set the path locally. Use a dedicated writable folder for input and SAS output. */
%let project_dir=/path/to/private/data;
%let case_a=;
%let case_b=;
options validvarname=any;
ods graphics on;

/*======================================================================
  STEP 1. SET UP LIBRARY AND IMPORT RAW DATA
  Objective: Load the raw diabetes dataset and confirm its structure.
======================================================================*/
libname diablib "&project_dir";

proc import
    datafile="&project_dir/diabetes.csv"
    out=diablib.diabetes
    dbms=csv
    replace;
    getnames=yes;
run;

proc contents data=diablib.diabetes; run;
proc print data=diablib.diabetes(obs=10); run;

/*======================================================================
  OBJECTIVE 1. DATA QUALITY, MISSINGNESS AND ANALYSIS DATASET
======================================================================*/

/* STEP 2. Initial descriptive statistics and categorical checks. */
proc means data=diablib.diabetes n nmiss mean std min max;
    var age height weight chol glyhb;
run;

proc freq data=diablib.diabetes;
    tables gender frame location / missing;
run;

/* STEP 3. Quantify missingness in important clinical variables. */
proc means data=diablib.diabetes n nmiss;
    var age height weight chol hdl ratio glyhb waist hip
        'bp.1s'n 'bp.1d'n 'bp.2s'n 'bp.2d'n 'time.ppn'n;
run;

proc sql;
    select count(*) as Total_Observations,
           sum(missing(chol)) as Chol_Missing,
           calculated Chol_Missing/calculated Total_Observations*100
               as Chol_Missing_Pct format=8.2,
           sum(missing(glyhb)) as GlyHB_Missing,
           calculated GlyHB_Missing/calculated Total_Observations*100
               as GlyHB_Missing_Pct format=8.2,
           sum(missing(hdl)) as HDL_Missing,
           calculated HDL_Missing/calculated Total_Observations*100
               as HDL_Missing_Pct format=8.2,
           sum(missing('bp.1s'n)) as BP1S_Missing,
           calculated BP1S_Missing/calculated Total_Observations*100
               as BP1S_Missing_Pct format=8.2
    from diablib.diabetes;
quit;

/* STEP 4. Assess the outcome distribution and establish glyhb median. */
proc univariate data=diablib.diabetes normal;
    var glyhb;
    histogram glyhb / normal;
    qqplot glyhb / normal(mu=est sigma=est);
run;

proc univariate data=diablib.diabetes;
    var glyhb;
    output out=diablib.glyhb_stats median=glyhb_median;
run;

/* Established project decision: impute missing glyhb with median = 4.84. */
data diablib.diabetes_clean;
    set diablib.diabetes;
    if missing(glyhb) then glyhb=4.84;
run;

/* QC of glyhb imputation. */
proc means data=diablib.diabetes_clean n nmiss mean median;
    var glyhb;
run;

proc sql;
    select count(*) as Imputed_Records
    from diablib.diabetes_clean
    where glyhb=4.84;
quit;

/* STEP 5. Create primary analysis dataset and remove BP.2 variables
   that were not retained for the planned analysis. */
data diablib.diabetes_analysis;
    set diablib.diabetes_clean;
    drop 'bp.2s'n 'bp.2d'n;
run;

/* STEP 6. Handle established categorical/anthropometric imputations. */
data diablib.diabetes_analysis_clean;
    set diablib.diabetes_analysis;
    if missing(frame) then frame="medium";
run;

proc univariate data=diablib.diabetes_analysis_clean;
    var height weight;
run;

/* Established project decisions: height=66.02 and weight=172.50. */
data diablib.diabetes_analysis_final;
    set diablib.diabetes_analysis_clean;
    if missing(height) then height=66.02;
    if missing(weight) then weight=172.50;
run;

/* QC after data cleaning. */
proc means data=diablib.diabetes_analysis_final n nmiss;
run;

proc freq data=diablib.diabetes_analysis_final;
    tables gender frame location / missing;
run;

/* STEP 7. Derive BMI and BMI categories. */
data diablib.diabetes_analysis_final;
    set diablib.diabetes_analysis_final;

    height_m=height*0.0254;
    weight_kg=weight*0.45359237;
    bmi=weight_kg/(height_m**2);

    length bmi_category $15;
    if bmi < 18.5 then bmi_category="Underweight";
    else if bmi < 25 then bmi_category="Normal";
    else if bmi < 30 then bmi_category="Overweight";
    else bmi_category="Obese";
run;

proc means data=diablib.diabetes_analysis_final
           n nmiss mean median std min max;
    var bmi;
run;

proc freq data=diablib.diabetes_analysis_final;
    tables bmi_category / missing;
run;

/* Final analysis-dataset summary. */
proc means data=diablib.diabetes_analysis_final
           n nmiss mean median std min max;
    var age 'stab.glu'n glyhb chol hdl ratio height weight
        waist hip 'bp.1s'n 'bp.1d'n 'time.ppn'n bmi;
run;

/*======================================================================
  OBJECTIVE 2. DESCRIPTIVE AND BIVARIATE CLINICAL ANALYSIS
======================================================================*/

/* STEP 8. Outcome distribution and continuous-variable assessment. */
proc univariate data=diablib.diabetes_analysis_final normal;
    var glyhb;
    histogram glyhb / normal;
    qqplot glyhb / normal(mu=est sigma=est);
run;

proc univariate data=diablib.diabetes_analysis_final;
    var age 'stab.glu'n glyhb chol hdl ratio waist hip bmi;
run;

/* STEP 9. Compare glyhb by gender. */
proc means data=diablib.diabetes_analysis_final
           n mean median std min max;
    class gender;
    var glyhb;
run;

proc ttest data=diablib.diabetes_analysis_final;
    class gender;
    var glyhb;
run;

proc npar1way data=diablib.diabetes_analysis_final wilcoxon;
    class gender;
    var glyhb;
run;

/* STEP 10. Compare glyhb across BMI categories. */
proc means data=diablib.diabetes_analysis_final
           n mean median std min max;
    class bmi_category;
    var glyhb;
run;

/* Kruskal-Wallis test for multiple BMI categories. */
proc npar1way data=diablib.diabetes_analysis_final wilcoxon dscf;
    class bmi_category;
    var glyhb;
run;

/* STEP 11. Simple BMI-glyhb association. */
proc corr data=diablib.diabetes_analysis_final spearman;
    var bmi glyhb;
run;

proc reg data=diablib.diabetes_analysis_final;
    model glyhb=bmi;
run;
quit;

/*======================================================================
  OBJECTIVE 3. CANDIDATE PREDICTOR SCREENING AND MULTIVARIABLE MODELING
======================================================================*/

/* STEP 12. Correlation among candidate predictors. */
proc corr data=diablib.diabetes_analysis_final pearson nosimple;
    var age bmi 'stab.glu'n chol hdl ratio waist hip
        'bp.1s'n 'bp.1d'n;
run;

/* STEP 13. Spearman association of candidate predictors with glyhb. */
proc corr data=diablib.diabetes_analysis_final spearman;
    var glyhb;
    with age bmi 'stab.glu'n chol hdl ratio waist hip
         'bp.1s'n 'bp.1d'n;
run;

/* STEP 14. Initial full multiple regression with candidate clinical predictors. */
proc reg data=diablib.diabetes_analysis_final;
    model glyhb=age bmi 'stab.glu'n chol hdl 'bp.1s'n
        / vif tol clb;
run;
quit;

/* STEP 15. Identify model-variable missingness before regression imputation. */
proc means data=diablib.diabetes_analysis_final n nmiss;
    var age bmi 'stab.glu'n chol hdl 'bp.1s'n glyhb;
run;

proc print data=diablib.diabetes_analysis_final;
    var id age bmi 'stab.glu'n chol hdl 'bp.1s'n glyhb;
    where missing(age) or missing(bmi) or missing('stab.glu'n)
       or missing(chol) or missing(hdl) or missing('bp.1s'n)
       or missing(glyhb);
run;

/* STEP 16. Mean-impute regression predictors with remaining missing values.
   The project used mean imputation for chol, hdl and bp.1s. */
proc stdize data=diablib.diabetes_analysis_final
            out=diablib.diabetes_reg_imputed
            reponly method=mean;
    var chol hdl 'bp.1s'n;
run;

proc means data=diablib.diabetes_reg_imputed n nmiss mean std;
    var chol hdl 'bp.1s'n;
run;

/* STEP 17. Full multivariable model after predictor imputation. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age bmi 'stab.glu'n chol hdl 'bp.1s'n
        / vif tol clb;
run;
quit;

/* STEP 18. Assess whether categorical variables add an adjusted effect. */
proc glm data=diablib.diabetes_reg_imputed;
    class gender;
    model glyhb=age bmi 'stab.glu'n chol hdl 'bp.1s'n gender
        / solution clparm;
    lsmeans gender / pdiff cl;
run;
quit;

proc glm data=diablib.diabetes_reg_imputed;
    class location;
    model glyhb=age bmi 'stab.glu'n chol hdl 'bp.1s'n location
        / solution clparm;
run;
quit;

proc glm data=diablib.diabetes_reg_imputed;
    class frame;
    model glyhb=age bmi 'stab.glu'n chol hdl 'bp.1s'n frame
        / solution clparm;
run;
quit;

/* STEP 19. Reduced candidate model selected for final assessment. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol;
run;
quit;

/*======================================================================
  OBJECTIVE 4. FINAL MODEL DIAGNOSTICS AND ROBUST INFERENCE
======================================================================*/

/* STEP 20. Multicollinearity: VIF and tolerance. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol / vif tol;
    title "Final Candidate Model - VIF and Tolerance";
run;
quit;
title;

/* STEP 21. Detailed collinearity diagnostics. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol / vif tol collin;
    title "Final Candidate Model - Detailed Collinearity Diagnostics";
run;
quit;
title;

/* STEP 22. Functional-form assessment using quadratic terms. */
data diablib.glyhb_linearity;
    set diablib.diabetes_reg_imputed;
    age_sq=age**2;
    stabglu_sq='stab.glu'n**2;
    chol_sq=chol**2;
run;

proc reg data=diablib.glyhb_linearity;
    model glyhb=age age_sq 'stab.glu'n stabglu_sq chol chol_sq;
    title "Functional Form Assessment - Quadratic Terms";
run;
quit;
title;

/* STEP 23. Centered quadratic assessment for stab.glu. */
proc means data=diablib.diabetes_reg_imputed mean;
    var 'stab.glu'n;
    title "Mean of Stab.Glu for Centering";
run;
title;

data diablib.glyhb_linearity_centered;
    set diablib.diabetes_reg_imputed;
    stabglu_c='stab.glu'n-106.6724566;
    stabglu_c_sq=stabglu_c**2;
run;

proc reg data=diablib.glyhb_linearity_centered;
    model glyhb=age stabglu_c stabglu_c_sq chol / vif tol;
    title "Centered Quadratic Stab.Glu Assessment";
run;
quit;
title;

/* STEP 24. Save residuals for heteroscedasticity and normality checks. */
proc reg data=diablib.diabetes_reg_imputed noprint;
    model glyhb=age 'stab.glu'n chol;
    output out=diablib.glyhb_final_residuals
        r=residual
        p=predicted;
run;
quit;

/* STEP 25. Breusch-Pagan-type test using squared residuals. */
data diablib.glyhb_bp_test;
    set diablib.glyhb_final_residuals;
    residual_sq=residual**2;
run;

proc reg data=diablib.glyhb_bp_test;
    model residual_sq=age 'stab.glu'n chol;
    title "Breusch-Pagan Type Test for Heteroscedasticity";
run;
quit;
title;

/* STEP 26. Final residual normality assessment. */
proc univariate data=diablib.glyhb_final_residuals normal;
    var residual;
    histogram residual / normal;
    qqplot residual / normal(mu=est sigma=est);
    title "Normality Assessment of Final Model Residuals";
run;
title;

/* STEP 27. Final model with HC3 robust standard errors. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol
        / hcc hccmethod=3 vif tol;
    title "FINAL MODEL - HC3 Robust Standard Errors";
run;
quit;
title;

/*======================================================================
  OBJECTIVE 5. INFLUENCE, SENSITIVITY AND PREDICTION PERFORMANCE
======================================================================*/

/* STEP 28. Influence diagnostics for the final reduced model. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol;
    output out=diablib.reduced_diagnostics
        p=predicted
        r=residual
        rstudent=student_residual
        cookd=cooks_d
        h=leverage;
    title "Final Model Influence Diagnostics";
run;
quit;
title;

/* Flag records using studentized residuals and Cook's distance.
   The project used |studentized residual| > 3 OR Cook's D > 4/N. */
data diablib.reduced_flagged;
    set diablib.reduced_diagnostics;
    if abs(student_residual)>3 or cooks_d>(4/403);
run;

proc print data=diablib.reduced_flagged;
    var id age 'stab.glu'n chol glyhb predicted residual
        student_residual cooks_d leverage;
    title "Flagged Observations - Final Model";
run;
title;

%macro sensitivity;
%if %length(%superq(case_a)) and %length(%superq(case_b)) %then %do;
/* STEP 29. Inspect the strongest influential records in the original data. */
proc print data=diablib.diabetes_analysis_final;
    var id age gender bmi 'stab.glu'n chol hdl 'bp.1s'n 'bp.1d'n
        glyhb waist hip ratio frame location;
    where id in (&case_a,&case_b);
    title "Strongest Influential Observations";
run;
title;

/* STEP 30. Sensitivity analysis.
   Model 1 = all 403 observations.
   Models 2-4 assess each influential record and both records together. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol / hcc hccmethod=3;
    title "Sensitivity Model 1 - All Observations";
run;
quit;

proc reg data=diablib.diabetes_reg_imputed;
    where id ne &case_a;
    model glyhb=age 'stab.glu'n chol / hcc hccmethod=3;
    title "Sensitivity Model 2 - Excluding ID &case_a";
run;
quit;

proc reg data=diablib.diabetes_reg_imputed;
    where id ne &case_b;
    model glyhb=age 'stab.glu'n chol / hcc hccmethod=3;
    title "Sensitivity Model 3 - Excluding ID &case_b";
run;
quit;

proc reg data=diablib.diabetes_reg_imputed;
    where id not in (&case_a,&case_b);
    model glyhb=age 'stab.glu'n chol / hcc hccmethod=3;
    title "Sensitivity Model 4 - Excluding IDs &case_a and &case_b";
run;
quit;
title;

%end;
%else %put NOTE: Supply both local case IDs to enable optional sensitivity checks.;
%mend sensitivity;
%sensitivity;

/* STEP 31. Final full-model predictions and in-sample prediction error. */
proc reg data=diablib.diabetes_reg_imputed;
    model glyhb=age 'stab.glu'n chol;
    output out=diablib.final_predictions
        predicted=predicted
        residual=residual;
    title "Final Model Predictions";
run;
quit;
title;

data diablib.final_predictions;
    set diablib.final_predictions;
    abs_error=abs(glyhb-predicted);
    squared_error=(glyhb-predicted)**2;
run;

proc means data=diablib.final_predictions mean n;
    var abs_error squared_error;
    title "Final Model Prediction Error";
run;
title;

/*======================================================================
  FINAL MODEL SUMMARY

  Final equation:
    glyhb_hat = 0.64104 + 0.01420*age
              + 0.02927*stab.glu + 0.00547*chol

  Established full-model results:
    N = 403
    R-square = 0.5885
    Adjusted R-square = 0.5854
    Root MSE = 1.42307
    F(3,399) = 190.18, p < 0.0001

  HC3 robust p-values:
    age      = 0.0027
    stab.glu < 0.0001
    chol     = 0.0369

  Heteroscedasticity:
    Breusch-Pagan-type p < 0.0001; HC3 used for final inference.

  Residual normality:
    Normality tests significant; Q-Q plot shows tail departures.

  Sensitivity:
    Age and stab.glu remain robust after excluding IDs &case_a and &case_b.
    Cholesterol becomes non-significant (HC3 p = 0.0596) after excluding both.

  Prediction error on 403 observations:
    MAE = 0.9046162
    MSE = 2.0050263

  IMPORTANT:
    MAE/MSE are in-sample prediction-error measures, not independent
    test-set validation results.
======================================================================*/
