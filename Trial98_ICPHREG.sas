/* Trial 98: interval-censored Cox PH regression in SAS 9.4 */
/* Run in the repository directory, or specify full CSV paths. */

proc import datafile="trial98_SAS_input.csv"
    out=trial98 dbms=csv replace;
    getnames=yes;
    guessingrows=max;
run;

ods output ParameterEstimates=sas_estimates CovB=sas_covariance;

proc icphreg data=trial98;
    model (Left, Right) = Treatment Age Village2 Village3 Village4 Village5 Village6
        / base=splines(df=5) covb;
run;

proc export data=sas_estimates
    outfile="trial98_SAS_estimates.csv"
    dbms=csv replace;
run;

proc export data=sas_covariance
    outfile="trial98_SAS_covariance.csv"
    dbms=csv replace;
run;
