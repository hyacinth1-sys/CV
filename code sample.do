
///
tabstat   MSCI X SIZE LEV ROA ATO GROWTH BOARD INDEP DUAL BM TOBINQ, stat(n mean sd min max) col(stat)
///baseline
global controls"SIZE LEV ROA ATO GROWTH BOARD INDEP DUAL BM TOBINQ  "
reghdfe X MSCI ///
$controls , ///
absorb(stkcd year) ///
vce(cluster stkcd)
esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)

///dynamic
bysort stkcd: egen first_year = max(event year)
gen event = year - first_year
tab event

* 
forval i = 7(-1)2 {
    gen Pre_`i' = (event == -`i')
}

gen current = (event == 0)

forval i = 1(1)5 {
    gen Post_`i' = (event == `i')
}

* 
replace Pre_7 = 1 if event <= -7 & event != .
replace Post_5 = 1 if event >= 5 & event != .
* ==========================================


* 
reghdfe X  Pre_5 Pre_4 Pre_3 Pre_2 current Post_1 Post_2 Post_3  $controls  , ///
    absorb(stkcd year) vce(cluster stkcd)
    
* 
coefplot, ///
    keep( Pre_5 Pre_4 Pre_3 Pre_2 current Post_1 Post_2 Post_3) ///
    vertical ///
    yline(0, lpattern(dash)) ///
    xline(4.5, lpattern(dash)) ///
    coeflabels( ///
        Pre_5 = "-5" ///
        Pre_4= "-4" ///
        Pre_3 = "-3" ///
        Pre_2 = "-2" ///
        current = "0" ///
       Post_1 = "1" ///
        Post_2 = "2" ///
        Post_3 = "3" ///
        ) ///
    title("") ///
    ytitle("") ///
    xtitle("")
	
	
///Robustness test
///PSM
ssc install psmatch2, replace
ssc install pstest, replace

ssc install psmatch2, replace
which pstest
winsor2 Amihud,replace cuts(1,99)
bysort stkcd: egen treat = max(MSCI)
tab treat
psmatch2 treat $controls risk1 ANALYST Inst , ///
logit neighbor(1) caliper(0.05) common


reghdfe X MSCI ///
$controls if matched==1, ///
absorb(stkcd year) ///
vce(cluster stkcd)
esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)
pstest $controls, both graph
psmatch2 treat SIZE LEV ROA ATO GROWTH BOARD INDEP DUAL BM TOBINQ, ///
    logit neighbor(1) common caliper(0.05)

reghdfe X MSCI SIZE LEV ROA ATO GROWTH BOARD INDEP DUAL BM TOBINQ ///
    if _support == 1, absorb(stkcd year) vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)
	psmatch2 treat $controls, ///
    logit neighbor(3) caliper(0.05) common

* matched
capture drop matched
gen matched = (_support == 1 & _weight != .)

* regression
reghdfe X MSCI $controls ///
    if matched == 1, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)

est store psm_13

* balance
pstest $controls, both graph

* output
esttab psm_13, ///
    b(3) se(3) ///
    star(* 0.1 ** 0.05 *** 0.01) ///
    stats(N r2_a, labels("Observations" "Adjusted R-squared"))


ssc install csdid, replace
ssc install drdid, replace 
encode IndustryCode, gen(ind_id)
encode Stkcd,gen(stkcd)
* 1. 
replace first_did_Year = 0 if missing(first_did_Year)

* 2. 
replace first_did_Year = 0 if first_did_Year == 2222

* 3.
count if missing(first_did_Year)
preserve
xtset stkcd year
 	
///Robustness test
/// placebo test

*--------------------------------------------------
* Random placebo test: define program
*--------------------------------------------------

capture program drop placebo_random

program define placebo_random, rclass

    preserve

    * 
    capture drop treat_ever
    bysort stkcd: egen treat_ever = max(MSCI)
    replace treat_ever = 0 if missing(treat_ever)

    * 
    bysort stkcd: gen firm_once = (_n == 1)
    count if firm_once == 1 & treat_ever == 1
    local n_treat = r(N)

    * 
    gen rand_p = runiform() if firm_once == 1
    egen rank_p = rank(rand_p) if firm_once == 1

    gen fake_treat_firm_p = 0 if firm_once == 1
    replace fake_treat_firm_p = 1 if rank_p <= `n_treat' & firm_once == 1

    bysort stkcd: egen fake_treat_p = max(fake_treat_firm_p)

    * 
    gen fake_post_p = year >= 2018
    gen fake_MSCI_p = fake_treat_p * fake_post_p

    * 
    quietly reghdfe X fake_MSCI_p ///
        $controls, ///
        absorb(stkcd year) vce(cluster stkcd)

    return scalar coef = _b[fake_MSCI_p]
    return scalar se   = _se[fake_MSCI_p]
    return scalar t    = _b[fake_MSCI_p] / _se[fake_MSCI_p]
    return scalar p    = 2 * ttail(e(df_r), abs(_b[fake_MSCI_p] / _se[fake_MSCI_p]))

    restore

end
*--------------------------------------------------
* Run placebo simulation
*--------------------------------------------------

simulate coef=r(coef) se=r(se) t=r(t) p=r(p), ///
    reps(500) seed(202405): placebo_random
	list in 1/10
summarize coef p
*--------------------------------------------------
* Plot placebo coefficient distribution
*--------------------------------------------------

kdensity coef, ///
    xline(-0.561, lpattern(dash) lwidth(medthick)) ///
    xline(0, lpattern(solid)) ///
    xscale(range(-0.7 0.4)) ///
    title("Placebo Test: Random Treatment Group") ///
    xtitle("Estimated coefficients from placebo tests") ///
    ytitle("Density")
	
///control industry*year
reghdfe X MSCI SIZE LEV ROA ATO GROWTH BOARD INDEP DUAL BM TOBINQ, ///
    absorb(stkcd  industry#year) vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)
		


*==================================================
* . Sun & Abraham Event Study
*==================================================

* 1. 
ssc install eventstudyinteract, replace
ssc install avar, replace
ssc install reghdfe, replace
ssc install coefplot, replace



* 3.  cohort
capture drop cohort never_treat rel_year

gen cohort = first_year
replace cohort = event if missing(cohort) & !missing(event)

* 
gen never_treat = missing(cohort)

* 
gen rel_year = year - cohort

* 4.
capture drop L_5 L_4 L_3 L_2 F_0 F_1 F_2 F_3 F_4 F_5

gen L_5 = (rel_year <= -5)
gen L_4 = (rel_year == -4)
gen L_3 = (rel_year == -3)
gen L_2 = (rel_year == -2)

* 

gen F_0 = (rel_year == 0)
gen F_1 = (rel_year == 1)
gen F_2 = (rel_year == 2)
gen F_3 = (rel_year == 3)
gen F_4 = (rel_year == 4)
gen F_5 = (rel_year >= 5)

* 
foreach v in L_5 L_4 L_3 L_2 F_0 F_1 F_2 F_3 F_4 F_5 {
    replace `v' = 0 if never_treat == 1
}

* 5.  Sun & Abraham
eventstudyinteract Res ///
    L_5 L_4 L_3 L_2 F_0 F_1 F_2 F_3 ///
    $controls, ///
    absorb(stkcd year) ///
    cohort(cohort) ///
    control_cohort(never_treat) ///
    vce(cluster stkcd)

* 6. 
matrix b = e(b_iw)
matrix V = e(V_iw)

ereturn post b V

* 7. 
ereturn list
matrix list e(b)

* 8. 
test L_5 L_4 L_3 L_2

* 9. 
coefplot, ///
    keep(L_5 L_4 L_3 L_2 F_0 F_1 F_2 F_3 F_4 F_5) ///
    vertical ///
    yline(0, lpattern(dash)) ///
    xline(4.5, lpattern(dash)) ///
    coeflabels( ///
        L_5 = "-5" ///
        L_4 = "-4" ///
        L_3 = "-3" ///
        L_2 = "-2" ///
        F_0 = "0" ///
        F_1 = "1" ///
        F_2 = "2" ///
        F_3 = "3" ///
        ) ///
    title("") ///
    ytitle("") ///
    xtitle("")
	
///
*==================================================
* Callaway & Sant'Anna CS 估计量
*==================================================

ssc install csdid, replace
ssc install drdid, replace


* 1. 
replace HSGT = 0 if missing(HSGT)
replace ANALYST = 0 if missing(ANALYST)

* 2. gvar
capture drop gvar
gen gvar = first_year
replace gvar = 纳入年份 if missing(gvar) & !missing(纳入年份)
replace gvar = 0 if missing(gvar)

tab gvar

* 3.  TWFE
reghdfe X MSCI ///
    $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)

est store TWFE

* 4. Callaway & Sant'Anna 估计
csdid X ///
    $controls, ///
    ivar(stkcd) ///
    time(year) ///
    gvar(gvar) ///
    method(dripw) ///
    vce(cluster stkcd)

* 5. 
estat simple

* 6. 
estat event, window(-5 5)

* 7. 
csdid_plot

	
///Mechanism	
///RISK
xtset stkcd year
winsor2 risk1 risk2 Risk1 Risk2, replace cuts(1 99)

reghdfe risk1 MSCI $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)

///ANALYST

reghdfe ANALYST MSCI $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)

///Inst
winsor2 Inst, replace cuts(1 99)
reghdfe Inst MSCI $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)

///CROSS-SECTIONAL
global controls"SIZE LEV ROA ATO GROWTH BOARD INDEP DUAL BM TOBINQ  "
gen MSCI_highpre = MSCI * high_pre_mean
reghdfe X MSCI high_pre_mean MSCI_highpre $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)
	est store m1

gen MSCI_HighMarket1 = MSCI*HighMarket1
reghdfe X MSCI HighMarket1 MSCI_HighMarket1 $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)
	est store m2
	
gen MSCI_HighFC5 = MSCI * HighFC

reghdfe X MSCI HighFC5 MSCI_HighFC $controls, ///
    absorb(stkcd year) ///
    vce(cluster stkcd)
	esttab, b(3)  se(3) star(* 0.1 ** 0.05 *** 0.01)
	est store m3
	

