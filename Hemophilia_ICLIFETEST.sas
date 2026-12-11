/* Hemophilia data: Compare survival curves based on Sun's scores */
/* Specify full CSV paths */
proc import datafile="hemophilia_SAS_input.csv"
    out=hemo dbms=csv replace;
    getnames=yes;
    guessingrows=max;
run;

/* Nonparametric survival estimation */
proc iclifetest data=hemo outsurv=sas_survival;
    time (Left, Right);
    strata Group;
run;

/* Four-group comparison */
proc iclifetest data=hemo;
    time (Left, Right);
    test Group / weight=sun;
run;

/* Export survival estimates for R */
proc export data=sas_survival
    outfile="hemophilia_SAS_survival.csv"
    dbms=csv replace;
run;
