/* jenner-check bundle: hjlhanjialin/SASKMI
 * This is a standalone extraction of the data-prep + PROC PHREG baseline
 * survival step from the %SASKMI macro (SASKMI.sas), copied close to
 * verbatim (macro variable references resolved to the caller's actual
 * arguments), followed by the same mock survival dataset used to exercise
 * it: a small competing-risks dataset in the shape of the README's own
 * Gnstudy EXAMPLE (AGE, RACE, REGION as covariates, CV_DEATH coded
 * 0=censor / 1=event of interest / 2=competing event, TIME2CV_DEATH as
 * time-to-event).
 *
 * This covers the macro's censoring-time PROC SQL query, its _id-tagging
 * and event-recoding DATA steps, its PROC PHREG with BASELINE ... METHOD=FH
 * (Fine-Gray-adjacent baseline survival estimation), and its DATA/PROC SORT
 * step combining the baseline survival output (g) with the always-surviving
 * competing-event subjects (g1) into gg -- the same sequence %SASKMI runs
 * before ever entering PROC IML.
 */

/************************************************************************************************************
       NAME: SASKMI.SAS (data-prep + PROC PHREG excerpt)
      TITLE: A SAS Macro to Perform Kaplan-Meier Multiple Imputation for Survival Analyses with Competing Events
     AUTHOR: Jialin Han, Stanford University
   Software: SAS Enterprise Guide 7.1
  CREATE ON: Dec 2020
  UPDATE ON: Apr 2021
  UPDATE ON: June 2024 - Fix Macro reach character limit problem
 DESCRIPTION: This program performs KMI on survival analysis with competing events

    Copyright (C) <2021>  <Jialin Han>

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.
***********************************************************************************************************/

/* ---- mock input data (shape of the README's own Gnstudy EXAMPLE) ---- */

data Gnstudy;
  infile datalines dsd dlm=' ' truncover;
  input AGE RACE $ REGION $ CV_DEATH TIME2CV_DEATH;
  datalines;
65 White West 1 4.9
79 White West 1 50.1
58 White East 0 4.8
50 Other West 0 31.5
59 Other East 1 22.4
59 White East 0 8.8
52 Other West 1 37.8
51 Other East 0 30.6
49 Other East 1 27.8
79 Black West 1 50.9
68 Black East 1 38.7
60 White West 1 48.3
73 Black East 0 23.6
66 White West 0 52.9
49 Other West 0 19.9
76 Other West 0 6.1
62 Black East 0 38.9
73 Black West 2 19.7
74 Black East 1 27.7
58 Black East 1 22.5
76 White East 0 30.7
53 Black West 1 54.3
69 White East 0 9.2
59 White West 2 10.8
63 White East 0 20.9
65 White East 1 48.0
80 Black West 0 6.6
70 White East 0 12.3
55 White West 1 6.5
54 Other East 2 34.1
49 White West 0 14.6
67 Other West 1 7.2
76 Black West 1 5.6
51 Other West 1 26.8
55 Other East 0 52.4
68 White East 1 17.1
50 Other West 1 50.0
67 White West 1 34.1
57 White West 1 13.2
78 Black West 0 60.0
;
run;

/* ---- macro arguments, resolved as %let (mirrors the README EXAMPLE call) ---- */
%let data    = Gnstudy;
%let time    = TIME2CV_DEATH;
%let event   = CV_DEATH;
%let class   = RACE REGION;
%let adjvar  = AGE RACE REGION;
%let eventcode = 1;
%let censcode  = 0;

/* ---- %SASKMI body, lines 33-89 of SASKMI.sas (validity checks through gg) ---- */

%if &event =  or &time =  %then %do;
%put ERROR: Argument 'time' or 'event' is missing with no default;
%abort cancel;
%end;

/*censor time*/
proc sql noprint;
select count(distinct &time) into: n_cens from &data where &event = &censcode;
quit;
%if &n_cens <= 1 %then %do;
%put ERROR: Argument kmi can not make imputation based on less than one censoring time;
%abort cancel;
%end;
proc sql noprint;
select distinct &time into: cens_time SEPARATED BY ' ' from &data where &event = &censcode
order by &time;
create table cens as
select distinct &time from &data where &event = &censcode order by &time;
quit;

/*Keep an overall _id to main dataset*/
data x_x;
set &data;
_id = _n_;
run;

/*Data need to impute*/
data xx;
set x_x(where= (&event not in (&eventcode., &censcode.)));
drop &event;
run;

data xxx;
set x_x(where= (&event in (&eventcode., &censcode.)));
run;

data x;
set x_x;
if &event ^= &censcode then &event = &eventcode; /*Convert three indicator into two*/
run;

/*
Cox model, treat censored as outcome
In order to get same estimate between R and SAS,
need to specific efron in ties and FH in baseline
Model time * censor code
*/
proc phreg data=x noprint;
class &class/ PARAM=reference;
model &time*&event(&eventcode) = &adjvar/ TIES=EFRON;
baseline out=g(keep=surv _id) covariates=xx timelist=&cens_time survival=surv/method=FH;
run;

data g1;
set xx;
surv = 1;
keep surv _id;
run;

data gg;
set g g1;
run;

proc sort data=gg;
by _id descending surv;
run;

/* ---- prefix ends here; show what the macro's PHREG step produced ---- */
proc print data=gg(obs=20) noobs;
run;

proc means data=gg n mean min max;
  var surv;
run;
