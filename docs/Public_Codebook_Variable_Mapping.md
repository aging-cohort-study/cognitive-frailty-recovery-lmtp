# Survey variables and scoring rules

The five surveys contribute 24 study waves, including the history wave in each cohort. The tables give public field names, the study calendar and the scoring rules for each wave. The companion CSV contains one row per cohort, wave and measure. Neither file contains participant records.

## Reading the crosswalk

Names appear in lowercase. In the Harmonized CHARLS Stata file, use uppercase names for harmonized fields. Read repeated questionnaire names in the indicated wave file. Trailing underscores form part of the two SHARE questionnaire names. A dash marks a field outside the definition for that wave. Numerical codes apply only to the specified fields. The model uses supplied living states. The scoring rules below describe their construction before analysis.

Public documentation includes the [Gateway harmonized codebooks](https://g2aging.org/harmonized-data/get-data) and the study links below. The versions shown are those used here. Years are nominal study years, which can differ from actual interview dates.

| Survey | Main data product | History wave | Interval starts | Selected follow-up |
|---|---|---|---|---|
| [HRS](https://hrs.isr.umich.edu/documentation/codebooks) | RAND HRS Longitudinal File 1992–2022 v2 | 10 | 11, 12, 13, 14 | 12, 13, 14, 15 |
| [SHARE](https://share-eric.eu/data/data-documentation/questionnaires) | Harmonized SHARE G, Release 9.0.0 | 5 | 6, 8 | 8 or 7, then 9 |
| [CHARLS](https://charls.pku.edu.cn/en/Data/a2013_CHARLS_Wave2.htm) | Harmonized CHARLS D | 1 | 2, 3 | 3, 4 |
| [ELSA](https://www.elsa-project.ac.uk/study-documentation?page=1) | Harmonized ELSA H, UKDS 5050 | 6 | 7, 8, 9 | 8, 9, 10 |
| [MHAS](https://www.mhasweb.org/Documentation/Questionnaires.aspx) | Harmonized MHAS D | 3 | 4, 5 | 5, 6 |

## From interviews to intervals

Baseline requires an interview flag of 1 or a recorded age, age at least 50 and an assigned living state. An interval can begin at any listed start with age at least 50 and one or both impairments, provided no earlier death was recorded. SHARE includes countries with at least 100 baseline-eligible adults and at least one observed living state at each of waves 8 and 9.

SHARE interval 1 uses a single follow-up. Death codes at either wave 7 or 8 take priority. Otherwise use the wave 8 state, falling back to wave 7 if needed. Wave 8 is the second start. For this start, take each social, digital and state history from wave 7 when observed and wave 6 otherwise. For every other interval, use the immediately preceding survey wave for history.

In the four mortality-linked cohorts a status code of 5 or 6 at follow-up identifies death. Without an observed living state, a death year through the nominal end year also identifies death. Death has code 4 and ends follow-up. ELSA lacks linked mortality in these follow-up waves. Status 9 is unknown. Unassigned outcomes without recorded death are censored.

## Living states and endpoints

1. Require a wave interview flag of 1. All listed diagnosis fields must equal zero. Missing or positive diagnosis codes prevent classification. MHAS has no diagnostic exclusion in this definition.
2. Divide the sum of scored deficits by the number with valid scores, requiring at least 24 of 29. Round the index to 12 decimal places and classify frailty at 0.25 or above. SHARE requires all 24 available items. CHARLS has 28 items in waves 1–3 and 27 in wave 4.
3. Require an education group and all three cognitive scores. A score is low if strictly below the cohort-, wave- and education-specific mean minus 1.5 standard deviations. At least two low scores define cognitive impairment. The tables show the cutoffs for groups 1, 2 and 3 to four decimal places. Use the full precision in the CSV for calculations. These norms precede selection of impaired intervals.
4. Code neither impairment as 0, frailty alone as 1, cognitive impairment alone as 2 and both as 3. Return to robustness requires destination 0. A reduction in impaired domains requires destination 0 from a single impairment or destination 0, 1 or 2 from both. A switch from 2 to 1 leaves the number unchanged. Death counts as zero for both endpoints.

## Engagement and adjustment

Social participation and digital or remote contact each score 0 or 1. Their sum is the channel count. The policy increases this count by one up to a maximum of two. The four-category exposure code equals social participation plus twice the digital indicator. The question wording and reference periods vary by survey.

Adjustment uses the 12 listed covariates, initial state, interval number, three history variables and SHARE country. Negative numerical codes in the analysis extracts are set to missing, including negative incomes. Unless a specific rule applies, values outside the listed codes remain missing. For MHAS, use the first available value of each field across person records. Covariates such as education used in adjustment can differ from the inputs to the state classification.

## HRS

RAND HRS Longitudinal File 1992–2022 v2.

The [HRS core questionnaire, section W](https://hrs.isr.umich.edu/sites/default/files/meta/2018/core/codebook/h18w_r.htm) includes internet activities such as purchases and information searches in the question on regular use.

### Frailty index

| Measure | W10 (2010) | W11 (2012) | W12 (2014) | W13 (2016) | W14 (2018) | W15 (2020) |
|---|---|---|---|---|---|---|
| FI01 Self-rated health | `r10shlt` | `r11shlt` | `r12shlt` | `r13shlt` | `r14shlt` | `r15shlt` |
| FI02 Difficulty dressing | `r10dressa` | `r11dressa` | `r12dressa` | `r13dressa` | `r14dressa` | `r15dressa` |
| FI03 Difficulty bathing | `r10batha` | `r11batha` | `r12batha` | `r13batha` | `r14batha` | `r15batha` |
| FI04 Difficulty eating | `r10eata` | `r11eata` | `r12eata` | `r13eata` | `r14eata` | `r15eata` |
| FI05 Difficulty getting into or out of bed | `r10beda` | `r11beda` | `r12beda` | `r13beda` | `r14beda` | `r15beda` |
| FI06 Difficulty using the toilet | `r10toilta` | `r11toilta` | `r12toilta` | `r13toilta` | `r14toilta` | `r15toilta` |
| FI07 Difficulty managing money | `r10moneya` | `r11moneya` | `r12moneya` | `r13moneya` | `r14moneya` | `r15moneya` |
| FI08 Difficulty taking medicines | `r10medsa` | `r11medsa` | `r12medsa` | `r13medsa` | `r14medsa` | `r15medsa` |
| FI09 Difficulty shopping | `r10shopa` | `r11shopa` | `r12shopa` | `r13shopa` | `r14shopa` | `r15shopa` |
| FI10 Difficulty preparing a meal | `r10mealsa` | `r11mealsa` | `r12mealsa` | `r13mealsa` | `r14mealsa` | `r15mealsa` |
| FI11 Difficulty walking | `r10walk1a` | `r11walk1a` | `r12walk1a` | `r13walk1a` | `r14walk1a` | `r15walk1a` |
| FI12 Difficulty rising from a chair | `r10chaira` | `r11chaira` | `r12chaira` | `r13chaira` | `r14chaira` | `r15chaira` |
| FI13 Difficulty climbing several flights of stairs | `r10climsa` | `r11climsa` | `r12climsa` | `r13climsa` | `r14climsa` | `r15climsa` |
| FI14 Difficulty stooping or kneeling | `r10stoopa` | `r11stoopa` | `r12stoopa` | `r13stoopa` | `r14stoopa` | `r15stoopa` |
| FI15 Difficulty lifting or carrying | `r10lifta` | `r11lifta` | `r12lifta` | `r13lifta` | `r14lifta` | `r15lifta` |
| FI16 Difficulty picking up a coin | `r10dimea` | `r11dimea` | `r12dimea` | `r13dimea` | `r14dimea` | `r15dimea` |
| FI17 Difficulty raising arms | `r10armsa` | `r11armsa` | `r12armsa` | `r13armsa` | `r14armsa` | `r15armsa` |
| FI18 Hypertension | `r10hibpe` | `r11hibpe` | `r12hibpe` | `r13hibpe` | `r14hibpe` | `r15hibpe` |
| FI19 Diabetes | `r10diabe` | `r11diabe` | `r12diabe` | `r13diabe` | `r14diabe` | `r15diabe` |
| FI20 Cancer | `r10cancre` | `r11cancre` | `r12cancre` | `r13cancre` | `r14cancre` | `r15cancre` |
| FI21 Lung disease | `r10lunge` | `r11lunge` | `r12lunge` | `r13lunge` | `r14lunge` | `r15lunge` |
| FI22 Heart disease | `r10hearte` | `r11hearte` | `r12hearte` | `r13hearte` | `r14hearte` | `r15hearte` |
| FI23 Stroke | `r10stroke` | `r11stroke` | `r12stroke` | `r13stroke` | `r14stroke` | `r15stroke` |
| FI24 Arthritis | `r10arthre` | `r11arthre` | `r12arthre` | `r13arthre` | `r14arthre` | `r15arthre` |
| FI25 Depressed mood | `r10depres` | `r11depres` | `r12depres` | `r13depres` | `r14depres` | `r15depres` |
| FI26 Everything felt like an effort | `r10effort` | `r11effort` | `r12effort` | `r13effort` | `r14effort` | `r15effort` |
| FI27 Restless sleep | `r10sleepr` | `r11sleepr` | `r12sleepr` | `r13sleepr` | `r14sleepr` | `r15sleepr` |
| FI28 Unhappiness | `r10whappy` | `r11whappy` | `r12whappy` | `r13whappy` | `r14whappy` | `r15whappy` |
| FI29 Lack of enjoyment | `r10enlife` | `r11enlife` | `r12enlife` | `r13enlife` | `r14enlife` | `r15enlife` |

| Items present in the wave | Deficit score |
|---|---|
| FI01 | Codes 1, 2, 3, 4, 5 score 0, 0.25, 0.50, 0.75, 1 respectively. |
| FI02–FI17 | 0 scores 0. Both 1 and 2 score 1. |
| FI18–FI27 | 0 scores 0 and 1 scores 1. |
| FI28–FI29 | Reverse the positive item. 0 scores 1 and 1 scores 0. |

### Cognition and eligibility

| Measure | W10 (2010) | W11 (2012) | W12 (2014) | W13 (2016) | W14 (2018) | W15 (2020) |
|---|---|---|---|---|---|---|
| C1 Immediate recall | `r10imrc` | `r11imrc` | `r12imrc` | `r13imrc` | `r14imrcp` | `r15imrcp` |
| C2 Delayed recall | `r10dlrc` | `r11dlrc` | `r12dlrc` | `r13dlrc` | `r14dlrcp` | `r15dlrcp` |
| C3 Date orientation | `r10mo`, `r10dy`, `r10yr`, `r10dw` | `r11mo`, `r11dy`, `r11yr`, `r11dw` | `r12mo`, `r12dy`, `r12yr`, `r12dw` | `r13mo`, `r13dy`, `r13yr`, `r13dw` | `r14mop`, `r14dyp`, `r14yrp`, `r14dwp` | `r15mop`, `r15dyp`, `r15yrp`, `r15dwp` |
| Education for cognitive norms | `raeduc` | `raeduc` | `raeduc` | `raeduc` | `raeduc` | `raeduc` |
| Interview in this wave | `inw10` | `inw11` | `inw12` | `inw13` | `inw14` | `inw15` |
| Alzheimer’s disease or dementia | `r10alzhee`, `r10demene` | `r11alzhee`, `r11demene` | `r12alzhee`, `r12demene` | `r13alzhee`, `r13demene` | `r14alzhee`, `r14demene` | `r15alzhee`, `r15demene` |

Education for cognitive norms uses the following grouping. 1 maps to group 1, 2–4 to group 2 and 5 to group 3. For immediate and delayed recall, use the score from 0 to 10 inclusive. For date orientation, sum correct responses for month, day of month, year and weekday. Require all parts. Each scores 0 or 1.

| Wave | Education group | Immediate recall cutoff | Delayed recall cutoff | Orientation cutoff |
|---|---|---|---|---|
| 10 | 1 | 2.0302 | 0.4701 | 2.4108 |
| 10 | 2 | 3.0074 | 1.3958 | 2.8794 |
| 10 | 3 | 3.6060 | 2.0396 | 3.1268 |
| 11 | 1 | 1.8567 | 0.2457 | 2.1952 |
| 11 | 2 | 2.7241 | 1.2131 | 2.7616 |
| 11 | 3 | 3.2443 | 1.7912 | 2.8896 |
| 12 | 1 | 1.6967 | 0.1790 | 2.1542 |
| 12 | 2 | 2.6925 | 1.2300 | 2.7287 |
| 12 | 3 | 3.2679 | 1.8747 | 2.8980 |
| 13 | 1 | 1.9965 | 0.4776 | 2.3138 |
| 13 | 2 | 2.8813 | 1.3553 | 2.8245 |
| 13 | 3 | 3.5486 | 2.1517 | 3.0410 |
| 14 | 1 | 2.1557 | 0.4552 | 2.1862 |
| 14 | 2 | 2.8530 | 1.2495 | 2.7026 |
| 14 | 3 | 3.4340 | 2.0429 | 2.8701 |
| 15 | 1 | 1.7835 | 0.2206 | 2.3829 |
| 15 | 2 | 2.6087 | 1.1786 | 2.8093 |
| 15 | 3 | 3.1177 | 1.8690 | 3.0225 |

### Mortality

| Measure | W11 (2012) | W12 (2014) | W13 (2016) | W14 (2018) | W15 (2020) |
|---|---|---|---|---|---|
| Interview status | `r11iwstat` | `r12iwstat` | `r13iwstat` | `r14iwstat` | `r15iwstat` |
| Year of death | `radyear` | `radyear` | `radyear` | `radyear` | `radyear` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Interview status | 11, 12, 13, 14, 15 | RAND HRS Longitudinal File 1992–2022 v2 | At follow-up, codes 5 or 6 indicate death and override any living state. |
| Year of death | 11, 12, 13, 14, 15 | RAND HRS Longitudinal File 1992–2022 v2 | If no living state is available and the year of death is at or before the nominal interval end year, assign death. |

### Engagement

| Measure | W10 (2010) | W11 (2012) | W12 (2014) | W13 (2016) | W14 (2018) |
|---|---|---|---|---|---|
| Social participation | `mlb001c`, `mlb001d`, `mlb001f`, `mlb001g` | `nlb001c`, `nlb001d`, `nlb001f`, `nlb001g` | `olb001c`, `olb001d`, `olb001f`, `olb001g` | `plb001c`, `plb001d`, `plb001f`, `plb001g` | `qlb001c`, `qlb001d`, `qlb001f`, `qlb001g` |
| Digital or remote contact | `r10email` | `r11email` | `r12email` | `r13email` | `r14email` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Social participation | 10, 11, 12, 13, 14 | HRS leave-behind questionnaire | Require codes 1–7 on all four items covering volunteering, charity work, a sport or social club and a nonreligious organization. Code 1 if any frequency is 1–5 (at least monthly), otherwise 0. |
| Digital or remote contact | 10 | Harmonized HRS D | The core question mw303 covers regular internet use for email or other purposes. In the harmonized field, keep 1 for yes and 0 for no. |
| Digital or remote contact | 11 | Harmonized HRS D | The core question nw303 covers regular internet use for email or other purposes. In the harmonized field, keep 1 for yes and 0 for no. |
| Digital or remote contact | 12 | Harmonized HRS D | The core question ow303 covers regular internet use for email or other purposes. In the harmonized field, keep 1 for yes and 0 for no. |
| Digital or remote contact | 13 | Harmonized HRS D | The core question pw303 covers regular internet use for email or other purposes. In the harmonized field, keep 1 for yes and 0 for no. |
| Digital or remote contact | 14 | Harmonized HRS D | The core question qw303 covers regular internet use for email or other purposes. In the harmonized field, keep 1 for yes and 0 for no. |

### Start-wave covariates

| Measure | W11 (2012) | W12 (2014) | W13 (2016) | W14 (2018) |
|---|---|---|---|---|
| Age in years | `r11agey_e` | `r12agey_e`, `r11agey_e` | `r13agey_e`, `r11agey_e` | `r14agey_e`, `r11agey_e` |
| Sex | `rasex` | `rasex` | `rasex` | `rasex` |
| Educational attainment | `raeducl` | `raeducl` | `raeducl` | `raeducl` |
| Married or partnered | `r11mstat` | `r12mstat` | `r13mstat` | `r14mstat` |
| Household income quartile | `h11itot` | `h12itot` | `h13itot` | `h14itot` |
| Employment | `r11lbrf` | `r12lbrf` | `r13lbrf` | `r14lbrf` |
| Smoking | `r11smokev`, `r11smoken` | `r12smokev`, `r12smoken` | `r13smokev`, `r13smoken` | `r14smokev`, `r14smoken` |
| Alcohol use | `r11drink` | `r12drink` | `r13drink` | `r14drink` |
| Physical activity | `r11vgactx`, `r11mdactx` | `r12vgactx`, `r12mdactx` | `r13vgactx`, `r13mdactx` | `r14vgactx`, `r14mdactx` |
| Body mass index category | `r11bmi` | `r12bmi` | `r13bmi` | `r14bmi` |
| Chronic disease | `r11conde` | `r12conde` | `r13conde` | `r14conde` |
| Loneliness | `r11lblonely3` | `r12lblonely3` | `r13lblonely3` | `r14lblonely3` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Age in years | 11 | RAND HRS Longitudinal File 1992–2022 v2 | Use recorded start age. |
| Age in years | 12 | RAND HRS Longitudinal File 1992–2022 v2 | Use recorded start age. If missing, use baseline age plus 2 years. |
| Age in years | 13 | RAND HRS Longitudinal File 1992–2022 v2 | Use recorded start age. If missing, use baseline age plus 4 years. |
| Age in years | 14 | RAND HRS Longitudinal File 1992–2022 v2 | Use recorded start age. If missing, use baseline age plus 6 years. |
| Sex | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Subtract 1. Codes 1 and 2 become 0 and 1. |
| Educational attainment | 11, 12, 13, 14 | Harmonized HRS D | Retain only codes 1, 2 and 3. |
| Married or partnered | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | 1, 2 or 3 becomes 1. 4, 5, 7 or 8 becomes 0. |
| Household income quartile | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Remove negative values. Use quartiles 1–4 of nonmissing income across the matched cohort at this wave before age, country and state restrictions. Include boundary ties in the lower quartile. |
| Employment | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Code 1 for nonworking (3, 6, 7), 2 for working (1, 2) and 3 for retired (4, 5). |
| Smoking | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | In order, assign 3 for current = 1, 2 for ever = 1 and current = 0, then 1 for ever = 0. |
| Alcohol use | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Retain the wave-specific nonnegative code. |
| Physical activity | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Score 1 if either vigorous or moderate activity has code 1–4. Otherwise score 0 if either has code 5. Leave other cases missing. |
| Body mass index category | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Chronic disease | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | Keep zero as 0 and cap the count at 1. |
| Loneliness | 11, 12, 13, 14 | RAND HRS Longitudinal File 1992–2022 v2 | 1 becomes 0 and values above 1 become 1. Exclude values below 1. |

## SHARE

Harmonized SHARE G, Release 9.0.0.

Wave identifiers are [10.6103/SHARE.w5.900](https://doi.org/10.6103/SHARE.w5.900), [10.6103/SHARE.w6.900](https://doi.org/10.6103/SHARE.w6.900), [10.6103/SHARE.w7.900](https://doi.org/10.6103/SHARE.w7.900), [10.6103/SHARE.w8.900](https://doi.org/10.6103/SHARE.w8.900), [10.6103/SHARE.w9.900](https://doi.org/10.6103/SHARE.w9.900).

### Frailty index

| Measure | W5 (2013) | W6 (2015) | W7 (2017) | W8 (2019) | W9 (2022) |
|---|---|---|---|---|---|
| FI01 Self-rated health | `r5shlt` | `r6shlt` | `r7shlt` | `r8shlt` | `r9shlt` |
| FI02 Difficulty dressing | `r5dressa` | `r6dressa` | `r7dressa` | `r8dressa` | `r9dressa` |
| FI03 Difficulty bathing | `r5batha` | `r6batha` | `r7batha` | `r8batha` | `r9batha` |
| FI04 Difficulty eating | `r5eata` | `r6eata` | `r7eata` | `r8eata` | `r9eata` |
| FI05 Difficulty getting into or out of bed | `r5beda` | `r6beda` | `r7beda` | `r8beda` | `r9beda` |
| FI06 Difficulty using the toilet | `r5toilta` | `r6toilta` | `r7toilta` | `r8toilta` | `r9toilta` |
| FI07 Difficulty managing money | `r5moneya` | `r6moneya` | `r7moneya` | `r8moneya` | `r9moneya` |
| FI08 Difficulty taking medicines | `r5medsa` | `r6medsa` | `r7medsa` | `r8medsa` | `r9medsa` |
| FI09 Difficulty shopping | `r5shopa` | `r6shopa` | `r7shopa` | `r8shopa` | `r9shopa` |
| FI10 Difficulty preparing a meal | `r5mealsa` | `r6mealsa` | `r7mealsa` | `r8mealsa` | `r9mealsa` |
| FI11 Difficulty walking | `r5walk100a` | `r6walk100a` | `r7walk100a` | `r8walk100a` | `r9walk100a` |
| FI12 Difficulty rising from a chair | `r5chaira` | `r6chaira` | `r7chaira` | `r8chaira` | `r9chaira` |
| FI13 Difficulty climbing several flights of stairs | `r5climsa` | `r6climsa` | `r7climsa` | `r8climsa` | `r9climsa` |
| FI14 Difficulty stooping or kneeling | `r5stoopa` | `r6stoopa` | `r7stoopa` | `r8stoopa` | `r9stoopa` |
| FI15 Difficulty lifting or carrying | `r5lifta` | `r6lifta` | `r7lifta` | `r8lifta` | `r9lifta` |
| FI16 Difficulty picking up a coin | `r5dimea` | `r6dimea` | `r7dimea` | `r8dimea` | `r9dimea` |
| FI17 Difficulty raising arms | `r5armsa` | `r6armsa` | `r7armsa` | `r8armsa` | `r9armsa` |
| FI18 Hypertension | `r5hibpe` | `r6hibpe` | `r7hibpe` | `r8hibpe` | `r9hibpe` |
| FI19 Diabetes | `r5diabe` | `r6diabe` | `r7diabe` | `r8diabe` | `r9diabe` |
| FI20 Cancer | `r5cancre` | `r6cancre` | `r7cancre` | `r8cancre` | `r9cancre` |
| FI21 Lung disease | `r5lunge` | `r6lunge` | `r7lunge` | `r8lunge` | `r9lunge` |
| FI22 Heart disease | `r5hearte` | `r6hearte` | `r7hearte` | `r8hearte` | `r9hearte` |
| FI23 Stroke | `r5stroke` | `r6stroke` | `r7stroke` | `r8stroke` | `r9stroke` |
| FI24 Arthritis | `r5arthre` | `r6arthre` | `r7arthre` | `r8arthre` | `r9arthre` |
| FI25 Depressed mood | — | — | — | — | — |
| FI26 Everything felt like an effort | — | — | — | — | — |
| FI27 Restless sleep | — | — | — | — | — |
| FI28 Unhappiness | — | — | — | — | — |
| FI29 Lack of enjoyment | — | — | — | — | — |

| Items present in the wave | Deficit score |
|---|---|
| FI01 | Codes 1, 2, 3, 4, 5 score 0, 0.25, 0.50, 0.75, 1 respectively. |
| FI02–FI24 | 0 scores 0 and 1 scores 1. |

### Cognition and eligibility

| Measure | W5 (2013) | W6 (2015) | W7 (2017) | W8 (2019) | W9 (2022) |
|---|---|---|---|---|---|
| C1 Immediate recall | `r5imrc` | `r6imrc` | `r7imrc` | `r8imrc` | `r9imrc` |
| C2 Delayed recall | `r5dlrc` | `r6dlrc` | `r7dlrc` | `r8dlrc` | `r9dlrc` |
| C3 Date orientation | `r5mo`, `r5dy`, `r5yr`, `r5dw` | `r6mo`, `r6dy`, `r6yr`, `r6dw` | `r7mo`, `r7dy`, `r7yr`, `r7dw` | `r8mo`, `r8dy`, `r8yr`, `r8dw` | `r9mo`, `r9dy`, `r9yr`, `r9dw` |
| Education for cognitive norms | `raeducl` | `raeducl` | `raeducl` | `raeducl` | `raeducl` |
| Interview in this wave | `inw5` | `inw6` | `inw7` | `inw8` | `inw9` |
| Dementia or Parkinson’s disease | `r5alzdeme`, `r5parkine` | `r6alzdeme`, `r6parkine` | `r7alzdeme`, `r7parkine` | `r8alzdeme`, `r8parkine` | `r9alzdeme`, `r9parkine` |

Education for cognitive norms uses the following grouping. Use groups 1, 2 and 3 as recorded. For immediate and delayed recall, use the score from 0 to 10 inclusive. For date orientation, sum correct responses for month, day of month, year and weekday. Require all parts. Each scores 0 or 1.

| Wave | Education group | Immediate recall cutoff | Delayed recall cutoff | Orientation cutoff |
|---|---|---|---|---|
| 5 | 1 | 1.8596 | 0.0886 | 3.0018 |
| 5 | 2 | 3.1537 | 1.0459 | 3.2840 |
| 5 | 3 | 3.6579 | 1.8494 | 3.3973 |
| 6 | 1 | 2.0334 | 0.1346 | 2.9810 |
| 6 | 2 | 3.2255 | 1.2121 | 3.3419 |
| 6 | 3 | 3.7054 | 1.8720 | 3.4187 |
| 7 | 1 | 2.0202 | 0.0973 | 2.8705 |
| 7 | 2 | 3.1379 | 1.0539 | 3.3076 |
| 7 | 3 | 3.5258 | 1.5979 | 3.3255 |
| 8 | 1 | 2.0061 | 0.0400 | 2.8954 |
| 8 | 2 | 3.1484 | 1.1004 | 3.3139 |
| 8 | 3 | 3.7350 | 1.7937 | 3.3813 |
| 9 | 1 | 2.0211 | 0.0947 | 2.9271 |
| 9 | 2 | 3.0940 | 1.0223 | 3.3520 |
| 9 | 3 | 3.7028 | 1.7574 | 3.3878 |

### Mortality

| Measure | W6 (2015) | W7 (2017) | W8 (2019) | W9 (2022) |
|---|---|---|---|---|
| Interview status | `r6iwstat` | `r7iwstat` | `r8iwstat` | `r9iwstat` |
| Year of death | `radyear` | `radyear` | `radyear` | `radyear` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Interview status | 6, 7, 8, 9 | Harmonized SHARE G, Release 9.0.0 | At follow-up, codes 5 or 6 indicate death and override any living state. In SHARE interval 1 check both waves 7 and 8. |
| Year of death | 6, 7, 8, 9 | Harmonized SHARE G, Release 9.0.0 | If no living state is available and the year of death is at or before the nominal interval end year, assign death. |

### Engagement

| Measure | W5 (2013) | W6 (2015) | W7 (2017) | W8 (2019) |
|---|---|---|---|---|
| Social participation | `r5socyr` | `r6socyr` | `r7socyr` | `r8socyr` |
| Digital or remote contact | `it004_` | `it004_` | `it004_` | `it004_` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Social participation | 5, 6, 7, 8 | Harmonized SHARE G, Release 9.0.0 | Any social activity in the past year. Keep 1 for yes and 0 for no. |
| Digital or remote contact | 5, 6, 7, 8 | SHARE IT module, Release 9.0.0 | Internet use in the past seven days. Map 1 to 1 and 5 to 0. |

### Start-wave covariates

| Measure | W6 (2015) | W8 (2019) |
|---|---|---|
| Age in years | `r6agey` | `r8agey`, `r6agey` |
| Sex | `ragender` | `ragender` |
| Educational attainment | `raeducl` | `raeducl` |
| Married or partnered | `r6mstat` | `r8mstat` |
| Household income quartile | `hh6itothhinc` | `hh8itothhinc` |
| Employment | `r6lbrf_s` | `r8lbrf_s` |
| Smoking | `r6smokev`, `r6smoken` | `r8smokev`, `r8smoken` |
| Alcohol use | `r6drinkxw` | `r8drinkxw` |
| Physical activity | `r6vgactx`, `r6mdactx` | `r8vgactx`, `r8mdactx` |
| Body mass index category | `r6bmi` | `r8bmi` |
| Chronic disease | `chronicw6` | `chronicw8` |
| Loneliness | `mh037_` | `mh037_` |
| Country | `country` | `country` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Age in years | 6 | Harmonized SHARE G, Release 9.0.0 | Use recorded start age. |
| Age in years | 8 | Harmonized SHARE G, Release 9.0.0 | Use recorded start age. If missing, use baseline age plus 4 years. |
| Sex | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Subtract 1. Codes 1 and 2 become 0 and 1. |
| Educational attainment | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Retain only codes 1, 2 and 3. |
| Married or partnered | 6, 8 | Harmonized SHARE G, Release 9.0.0 | 1, 2 or 3 becomes 1. 4, 5, 7 or 8 becomes 0. |
| Household income quartile | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Remove negative values. Use quartiles 1–4 of nonmissing income across the matched cohort at this wave before age, country and state restrictions. Include boundary ties in the lower quartile. |
| Employment | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Code 1 for nonworking (3, 4, 6, 7, 8), 2 for working (1, 2) and 3 for retired (5). |
| Smoking | 6, 8 | Harmonized SHARE G, Release 9.0.0 | In order, assign 3 for current = 1, 2 for ever = 1 and current = 0, then 1 for ever = 0. |
| Alcohol use | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Retain the wave-specific nonnegative code. |
| Physical activity | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Score 1 if either vigorous or moderate activity has code 1–4. Otherwise score 0 if either has code 5. Leave other cases missing. |
| Body mass index category | 6, 8 | Harmonized SHARE G, Release 9.0.0 | Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Chronic disease | 6, 8 | SHARE generated health variables, Release 9.0.0 | Keep zero as 0 and cap the count at 1. |
| Loneliness | 6, 8 | SHARE MH module, Release 9.0.0 | 1 or 2 becomes 1 and 3 becomes 0. |

## CHARLS

Harmonized CHARLS D.

The [CHARLS activity block](https://charls.pku.edu.cn/en/data/Household2013.pdf#page=91) uses the past month for both engagement measures.

### Frailty index

| Measure | W1 (2011) | W2 (2013) | W3 (2015) | W4 (2018) |
|---|---|---|---|---|
| FI01 Self-rated health | `r1shlt` | `r2shlt` | `r3shlt` | — |
| FI02 Difficulty dressing | `r1dressa` | `r2dressa` | `r3dressa` | `r4dressa` |
| FI03 Difficulty bathing | `r1batha` | `r2batha` | `r3batha` | `r4batha` |
| FI04 Difficulty eating | `r1eata` | `r2eata` | `r3eata` | `r4eata` |
| FI05 Difficulty getting into or out of bed | `r1beda` | `r2beda` | `r3beda` | `r4beda` |
| FI06 Difficulty using the toilet | `r1toilta` | `r2toilta` | `r3toilta` | `r4toilta` |
| FI07 Difficulty managing money | `r1moneya` | `r2moneya` | `r3moneya` | `r4moneya` |
| FI08 Difficulty taking medicines | `r1medsa` | `r2medsa` | `r3medsa` | `r4medsa` |
| FI09 Difficulty shopping | `r1shopa` | `r2shopa` | `r3shopa` | `r4shopa` |
| FI10 Difficulty preparing a meal | `r1mealsa` | `r2mealsa` | `r3mealsa` | `r4mealsa` |
| FI11 Difficulty walking | `r1walk100a` | `r2walk100a` | `r3walk100a` | `r4walk100a` |
| FI12 Difficulty rising from a chair | `r1chaira` | `r2chaira` | `r3chaira` | `r4chaira` |
| FI13 Difficulty climbing several flights of stairs | `r1climsa` | `r2climsa` | `r3climsa` | `r4climsa` |
| FI14 Difficulty stooping or kneeling | `r1stoopa` | `r2stoopa` | `r3stoopa` | `r4stoopa` |
| FI15 Difficulty lifting or carrying | `r1lifta` | `r2lifta` | `r3lifta` | `r4lifta` |
| FI16 Difficulty picking up a coin | `r1dimea` | `r2dimea` | `r3dimea` | `r4dimea` |
| FI17 Difficulty raising arms | `r1armsa` | `r2armsa` | `r3armsa` | `r4armsa` |
| FI18 Hypertension | `r1hibpe` | `r2hibpe` | `r3hibpe` | `r4hibpe` |
| FI19 Diabetes | `r1diabe` | `r2diabe` | `r3diabe` | `r4diabe` |
| FI20 Cancer | `r1cancre` | `r2cancre` | `r3cancre` | `r4cancre` |
| FI21 Lung disease | `r1lunge` | `r2lunge` | `r3lunge` | `r4lunge` |
| FI22 Heart disease | `r1hearte` | `r2hearte` | `r3hearte` | `r4hearte` |
| FI23 Stroke | `r1stroke` | `r2stroke` | `r3stroke` | `r4stroke` |
| FI24 Arthritis | `r1arthre` | `r2arthre` | `r3arthre` | `r4arthre` |
| FI25 Depressed mood | `r1depresl` | `r2depresl` | `r3depresl` | `r4depresl` |
| FI26 Everything felt like an effort | `r1effortl` | `r2effortl` | `r3effortl` | `r4effortl` |
| FI27 Restless sleep | `r1sleeprl` | `r2sleeprl` | `r3sleeprl` | `r4sleeprl` |
| FI28 Unhappiness | `r1whappyl` | `r2whappyl` | `r3whappyl` | `r4whappyl` |
| FI29 Lack of enjoyment | — | — | — | — |

| Items present in the wave | Deficit score |
|---|---|
| FI01 | Codes 1, 2, 3, 4, 5 score 0, 0.25, 0.50, 0.75, 1 respectively. |
| FI02–FI24 | 0 scores 0 and 1 scores 1. |
| FI25–FI27 | 1 or 2 scores 0. 3 or 4 scores 1. |
| FI28 | 1 or 2 scores 1. 3 or 4 scores 0. |

### Cognition and eligibility

| Measure | W1 (2011) | W2 (2013) | W3 (2015) | W4 (2018) |
|---|---|---|---|---|
| C1 Immediate recall | `r1imrc` | `r2imrc` | `r3imrc` | `r4imrc` |
| C2 Delayed recall | `r1dlrc` | `r2dlrc` | `r3dlrc` | `r4dlrc` |
| C3 Date orientation | `r1mo`, `r1dy`, `r1yr`, `r1dw` | `r2mo`, `r2dy`, `r2yr`, `r2dw` | `r3mo`, `r3dy`, `r3yr`, `r3dw` | `r4mo`, `r4dy`, `r4yr`, `r4dw` |
| Education for cognitive norms | `raeducl` | `raeducl` | `raeducl` | `raeducl` |
| Interview in this wave | `inw1` | `inw2` | `inw3` | `inw4` |
| Memory-related disease | `r1memrye` | `r2memrye` | `r3memrye` | `r4memrye` |

Education for cognitive norms uses the following grouping. 0 or 1 maps to group 1, 2 to group 2 and 3 to group 3. For immediate and delayed recall, use the score from 0 to 10 inclusive. For date orientation, sum correct responses for month, day of month, year and weekday. Require all parts. Each scores 0 or 1.

| Wave | Education group | Immediate recall cutoff | Delayed recall cutoff | Orientation cutoff |
|---|---|---|---|---|
| 1 | 1 | 1.5370 | 0.1745 | 1.4109 |
| 1 | 2 | 2.7649 | 1.3955 | 2.7208 |
| 1 | 3 | 3.1325 | 1.5768 | 3.0745 |
| 2 | 1 | 1.5914 | 0.1873 | 1.3457 |
| 2 | 2 | 2.8705 | 1.5364 | 2.6331 |
| 2 | 3 | 3.1180 | 1.9358 | 3.2242 |
| 3 | 1 | 1.0141 | -0.2710 | 1.2372 |
| 3 | 2 | 2.7126 | 1.3326 | 2.5128 |
| 3 | 3 | 3.1544 | 1.8319 | 3.0640 |
| 4 | 1 | 0.3116 | 0.1031 | 1.4090 |
| 4 | 2 | 1.9041 | 2.6801 | 2.5433 |
| 4 | 3 | 2.3710 | 3.6812 | 3.0339 |

### Mortality

| Measure | W2 (2013) | W3 (2015) | W4 (2018) |
|---|---|---|---|
| Interview status | `r2iwstat` | `r3iwstat` | `r4iwstat` |
| Year of death | `radyear` | `radyear` | `radyear` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Interview status | 2, 3, 4 | Harmonized CHARLS D | At follow-up, codes 5 or 6 indicate death and override any living state. |
| Year of death | 2, 3, 4 | Harmonized CHARLS D | If no living state is available and the year of death is at or before the nominal interval end year, assign death. |

### Engagement

| Measure | W1 (2011) | W2 (2013) | W3 (2015) |
|---|---|---|---|
| Social participation | `da056s1`, `da056s2`, `da056s3`, `da056s4`, `da056s5`, `da056s6`, `da056s7`, `da056s8`, `da056s9`, `da056s10`, `da056s11`, `da056s12` | `da056s1`, `da056s2`, `da056s3`, `da056s4`, `da056s5`, `da056s6`, `da056s7`, `da056s8`, `da056s9`, `da056s10`, `da056s11`, `da056s12` | `da056s1`, `da056s2`, `da056s3`, `da056s4`, `da056s5`, `da056s6`, `da056s7`, `da056s8`, `da056s9`, `da056s10`, `da056s11`, `da056s12` |
| Digital or remote contact | `da056s10` | `da056s10` | `da056s10` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Social participation | 1, 2, 3 | CHARLS Health Status and Functioning | Activities in the past month. Item i is selected if it equals i. Require a selected response (including 12 for none) or an explicit zero in the block, and nonmissing responses for items 1, 2, 4, 5 and 6. Score 1 for any of these five activities (friends, games or community club, sport or social club, community organization, volunteering or charity), otherwise 0. |
| Digital or remote contact | 1, 2, 3 | CHARLS Health Status and Functioning | Code 10 indicates internet use in the past month and scores 1. Otherwise score 0 if social activity is observed. Leave the rest missing. |

### Start-wave covariates

| Measure | W2 (2013) | W3 (2015) |
|---|---|---|
| Age in years | `r2agey` | `r3agey`, `r2agey` |
| Sex | `ragender` | `ragender` |
| Educational attainment | `raeducl` | `raeducl` |
| Married or partnered | `r2mstat` | `r3mstat` |
| Household income quartile | `hh2itot` | `hh3itot` |
| Employment | `r2lbrf_c` | `r3lbrf_c` |
| Smoking | `r2smokev`, `r2smoken` | `r3smokev`, `r3smoken` |
| Alcohol use | `r2drinkl` | `r3drinkl` |
| Physical activity | `r2vgact_c`, `r2mdact_c` | `r3vgact_c`, `r3mdact_c` |
| Body mass index category | `r2mbmi` | `r3mbmi`, `r2mbmi` |
| Chronic disease | `r2hibpe`, `r2diabe`, `r2cancre`, `r2lunge`, `r2hearte`, `r2stroke`, `r2arthre` | `r3hibpe`, `r3diabe`, `r3cancre`, `r3lunge`, `r3hearte`, `r3stroke`, `r3arthre` |
| Loneliness | `r2flonel` | `r3flonel` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Age in years | 2 | Harmonized CHARLS D | Use recorded start age. |
| Age in years | 3 | Harmonized CHARLS D | Use recorded start age. If missing, use baseline age plus 2 years. |
| Sex | 2, 3 | Harmonized CHARLS D | Subtract 1. Codes 1 and 2 become 0 and 1. |
| Educational attainment | 2, 3 | Harmonized CHARLS D | Retain only codes 1, 2 and 3. |
| Married or partnered | 2, 3 | Harmonized CHARLS D | 1, 2 or 3 becomes 1. 4, 5, 7 or 8 becomes 0. |
| Household income quartile | 2, 3 | Harmonized CHARLS D | Remove negative values. Use quartiles 1–4 of nonmissing income across the matched cohort at this wave before age, country and state restrictions. Include boundary ties in the lower quartile. |
| Employment | 2, 3 | Harmonized CHARLS D | Code 1 for nonworking (5, 6, 8), 2 for working (1, 2, 3, 4) and 3 for retired (7). |
| Smoking | 2, 3 | Harmonized CHARLS D | In order, assign 3 for current = 1, 2 for ever = 1 and current = 0, then 1 for ever = 0. |
| Alcohol use | 2, 3 | Harmonized CHARLS D | Retain the wave-specific nonnegative code. |
| Physical activity | 2, 3 | Harmonized CHARLS D | Score 1 if either vigorous or moderate activity has code 1. Otherwise score 0 if either has code 0. Leave other cases missing. |
| Body mass index category | 2 | Harmonized CHARLS D | Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Body mass index category | 3 | Harmonized CHARLS D | For missing or out-of-range wave 3 values, substitute wave 2. Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Chronic disease | 2, 3 | Harmonized CHARLS D | Any of the seven diseases coded 1 gives 1. Otherwise at least four zeros give 0. Leave other cases missing. |
| Loneliness | 2, 3 | Harmonized CHARLS D | 1–3 become 0 and 4 becomes 1. |

## ELSA

Harmonized ELSA H, UKDS 5050.

### Frailty index

| Measure | W6 (2012) | W7 (2014) | W8 (2016) | W9 (2018) | W10 (2021) |
|---|---|---|---|---|---|
| FI01 Self-rated health | `r6shlt` | `r7shlt` | `r8shlt` | `r9shlt` | `r10shlt` |
| FI02 Difficulty dressing | `r6dressa` | `r7dressa` | `r8dressa` | `r9dressa` | `r10dressa` |
| FI03 Difficulty bathing | `r6batha` | `r7batha` | `r8batha` | `r9batha` | `r10batha` |
| FI04 Difficulty eating | `r6eata` | `r7eata` | `r8eata` | `r9eata` | `r10eata` |
| FI05 Difficulty getting into or out of bed | `r6beda` | `r7beda` | `r8beda` | `r9beda` | `r10beda` |
| FI06 Difficulty using the toilet | `r6toilta` | `r7toilta` | `r8toilta` | `r9toilta` | `r10toilta` |
| FI07 Difficulty managing money | `r6moneya` | `r7moneya` | `r8moneya` | `r9moneya` | `r10moneya` |
| FI08 Difficulty taking medicines | `r6medsa` | `r7medsa` | `r8medsa` | `r9medsa` | `r10medsa` |
| FI09 Difficulty shopping | `r6shopa` | `r7shopa` | `r8shopa` | `r9shopa` | `r10shopa` |
| FI10 Difficulty preparing a meal | `r6mealsa` | `r7mealsa` | `r8mealsa` | `r9mealsa` | `r10mealsa` |
| FI11 Difficulty walking | `r6walk100a` | `r7walk100a` | `r8walk100a` | `r9walk100a` | `r10walk100a` |
| FI12 Difficulty rising from a chair | `r6chaira` | `r7chaira` | `r8chaira` | `r9chaira` | `r10chaira` |
| FI13 Difficulty climbing several flights of stairs | `r6climsa` | `r7climsa` | `r8climsa` | `r9climsa` | `r10climsa` |
| FI14 Difficulty stooping or kneeling | `r6stoopa` | `r7stoopa` | `r8stoopa` | `r9stoopa` | `r10stoopa` |
| FI15 Difficulty lifting or carrying | `r6lifta` | `r7lifta` | `r8lifta` | `r9lifta` | `r10lifta` |
| FI16 Difficulty picking up a coin | `r6dimea` | `r7dimea` | `r8dimea` | `r9dimea` | `r10dimea` |
| FI17 Difficulty raising arms | `r6armsa` | `r7armsa` | `r8armsa` | `r9armsa` | `r10armsa` |
| FI18 Hypertension | `r6hibpe` | `r7hibpe` | `r8hibpe` | `r9hibpe` | `r10hibpe` |
| FI19 Diabetes | `r6diabe` | `r7diabe` | `r8diabe` | `r9diabe` | `r10diabe` |
| FI20 Cancer | `r6cancre` | `r7cancre` | `r8cancre` | `r9cancre` | `r10cancre` |
| FI21 Lung disease | `r6lunge` | `r7lunge` | `r8lunge` | `r9lunge` | `r10lunge` |
| FI22 Heart disease | `r6hearte` | `r7hearte` | `r8hearte` | `r9hearte` | `r10hearte` |
| FI23 Stroke | `r6stroke` | `r7stroke` | `r8stroke` | `r9stroke` | `r10stroke` |
| FI24 Arthritis | `r6arthre` | `r7arthre` | `r8arthre` | `r9arthre` | `r10arthre` |
| FI25 Depressed mood | `r6depres` | `r7depres` | `r8depres` | `r9depres` | `r10depres` |
| FI26 Everything felt like an effort | `r6effort` | `r7effort` | `r8effort` | `r9effort` | `r10effort` |
| FI27 Restless sleep | `r6sleepr` | `r7sleepr` | `r8sleepr` | `r9sleepr` | `r10sleepr` |
| FI28 Unhappiness | `r6whappy` | `r7whappy` | `r8whappy` | `r9whappy` | `r10whappy` |
| FI29 Lack of enjoyment | `r6enlife` | `r7enlife` | `r8enlife` | `r9enlife` | `r10enlife` |

| Items present in the wave | Deficit score |
|---|---|
| FI01 | Codes 1, 2, 3, 4, 5 score 0, 0.25, 0.50, 0.75, 1 respectively. |
| FI02–FI27 | 0 scores 0 and 1 scores 1. |
| FI28–FI29 | Reverse the positive item. 0 scores 1 and 1 scores 0. |

### Cognition and eligibility

| Measure | W6 (2012) | W7 (2014) | W8 (2016) | W9 (2018) | W10 (2021) |
|---|---|---|---|---|---|
| C1 Immediate recall | `r6imrc` | `r7imrc` | `r8imrc` | `r9imrc` | `r10imrc` |
| C2 Delayed recall | `r6dlrc` | `r7dlrc` | `r8dlrc` | `r9dlrc` | `r10dlrc` |
| C3 Date orientation | `r6mo`, `r6dy`, `r6yr`, `r6dw` | `r7mo`, `r7dy`, `r7yr`, `r7dw` | `r8mo`, `r8dy`, `r8yr`, `r8dw` | `r9mo`, `r9dy`, `r9yr`, `r9dw` | `r10mo`, `r10dy`, `r10yr`, `r10dw` |
| Education for cognitive norms | `raeducl` | `raeducl` | `raeducl` | `raeducl` | `raeducl` |
| Interview in this wave | `inw6` | `inw7` | `inw8` | `inw9` | `inw10` |
| Dementia or Parkinson’s disease | `r6alzdeme`, `r6parkine` | `r7alzdeme`, `r7parkine` | `r8alzdeme`, `r8parkine` | `r9alzdeme`, `r9parkine` | `r10alzdeme`, `r10parkine` |

Education for cognitive norms uses the following grouping. Use groups 1, 2 and 3 as recorded. For immediate and delayed recall, use the score from 0 to 10 inclusive. For date orientation, sum correct responses for month, day of month, year and weekday. Require all parts. Each scores 0 or 1.

| Wave | Education group | Immediate recall cutoff | Delayed recall cutoff | Orientation cutoff |
|---|---|---|---|---|
| 6 | 1 | 2.4232 | 0.8665 | 2.6998 |
| 6 | 2 | 3.7866 | 2.2176 | 3.1193 |
| 6 | 3 | 4.3540 | 2.7526 | 3.3836 |
| 7 | 1 | 2.4912 | 0.5802 | 2.7387 |
| 7 | 2 | 3.6889 | 1.9060 | 3.1077 |
| 7 | 3 | 4.3822 | 2.5136 | 3.3429 |
| 8 | 1 | 2.6098 | 0.4131 | 2.6873 |
| 8 | 2 | 3.8270 | 1.8619 | 3.0447 |
| 8 | 3 | 4.2402 | 2.5107 | 3.2403 |
| 9 | 1 | 2.6644 | 0.5464 | 2.8013 |
| 9 | 2 | 3.7898 | 1.9473 | 3.1036 |
| 9 | 3 | 4.4083 | 2.7112 | 3.2608 |
| 10 | 1 | 2.4253 | 0.5396 | 2.7892 |
| 10 | 2 | 3.5495 | 1.8968 | 3.0890 |
| 10 | 3 | 4.1161 | 2.4794 | 3.2422 |

### Mortality

| Measure | W7 (2014) | W8 (2016) | W9 (2018) | W10 (2021) |
|---|---|---|---|---|
| Interview status | `r7iwstat` | `r8iwstat` | `r9iwstat` | `r10iwstat` |
| Year of death | — | — | — | — |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Interview status | 7, 8, 9, 10 | Harmonized ELSA H, UKDS 5050 | No death linkage. Code 9 is unknown. Do not infer death from non-interview. |
| Year of death | 7, 8, 9, 10 | Harmonized ELSA H, UKDS 5050 | No linked death year. |

### Engagement

| Measure | W6 (2012) | W7 (2014) | W8 (2016) | W9 (2018) |
|---|---|---|---|---|
| Social participation | `scorg01`, `scorg03`, `scorg04`, `scorg06`, `scorg07`, `scorg08`, `scorg09` | `scorg01`, `scorg03`, `scorg04`, `scorg06`, `scorg07`, `scorg08`, `scorg09` | `scorgpo`, `scorgrl`, `scorgch`, `scorgsc`, `scorgsp`, `scorg95`, `scorg96` | `scorgpo`, `scorgrl`, `scorgch`, `scorgsc`, `scorgsp`, `scorg95`, `scorg96` |
| Digital or remote contact | `scint` | `scint` | `scint` | `scint` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Social participation | 6, 7, 8, 9 | ELSA core questionnaire | Require 0 or 1 on the first six fields (political, religious, charitable, social, sports and other groups). Any membership scores 1, otherwise 0. The final field denotes none and is outside the sum. |
| Digital or remote contact | 6, 7, 8, 9 | ELSA core questionnaire | Internet or email use. Map frequencies 1–3 to 1 and 4–6 to 0. |

### Start-wave covariates

| Measure | W7 (2014) | W8 (2016) | W9 (2018) |
|---|---|---|---|
| Age in years | `r7agey` | `r8agey`, `r7agey` | `r9agey`, `r7agey` |
| Sex | `ragender` | `ragender` | `ragender` |
| Educational attainment | `raeducl` | `raeducl` | `raeducl` |
| Married or partnered | `r7mstat` | `r8mstat` | `r9mstat` |
| Household income quartile | `h7itot` | `h8itot` | `h9itot` |
| Employment | `r7lbrf_e` | `r8lbrf_e` | `r9lbrf_e` |
| Smoking | `r7smokev`, `r7smoken` | `r8smokev`, `r8smoken` | `r9smokev`, `r9smoken` |
| Alcohol use | `r7drink` | `r8drink` | `r9drink` |
| Physical activity | `r7vgactx_e`, `r7mdactx_e` | `r8vgactx_e`, `r8mdactx_e` | `r9vgactx_e`, `r9mdactx_e` |
| Body mass index category | `r6mbmi` | `r8mbmi` | `r8mbmi` |
| Chronic disease | `r7hibpe`, `r7diabe`, `r7cancre`, `r7lunge`, `r7hearte`, `r7stroke`, `r7arthre` | `r8hibpe`, `r8diabe`, `r8cancre`, `r8lunge`, `r8hearte`, `r8stroke`, `r8arthre` | `r9hibpe`, `r9diabe`, `r9cancre`, `r9lunge`, `r9hearte`, `r9stroke`, `r9arthre` |
| Loneliness | `r7lonely` | `r8lonely` | `r9lonely` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Age in years | 7 | Harmonized ELSA H, UKDS 5050 | Use recorded start age. |
| Age in years | 8 | Harmonized ELSA H, UKDS 5050 | Use recorded start age. If missing, use baseline age plus 2 years. |
| Age in years | 9 | Harmonized ELSA H, UKDS 5050 | Use recorded start age. If missing, use baseline age plus 4 years. |
| Sex | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Subtract 1. Codes 1 and 2 become 0 and 1. |
| Educational attainment | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Retain only codes 1, 2 and 3. |
| Married or partnered | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | 1, 2 or 3 becomes 1. 4, 5, 7 or 8 becomes 0. |
| Household income quartile | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Remove negative values. Use quartiles 1–4 of nonmissing income across the matched cohort at this wave before age, country and state restrictions. Include boundary ties in the lower quartile. |
| Employment | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Code 1 for nonworking (3, 6, 7), 2 for working (1, 2) and 3 for retired (4, 5). |
| Smoking | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | In order, assign 3 for current = 1, 2 for ever = 1 and current = 0, then 1 for ever = 0. |
| Alcohol use | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Retain the wave-specific nonnegative code. |
| Physical activity | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Score 1 if either vigorous or moderate activity has code 1–4. Otherwise score 0 if either has code 5. Leave other cases missing. |
| Body mass index category | 7 | Harmonized ELSA H, UKDS 5050 | Use measured body mass index from wave 6. Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Body mass index category | 8, 9 | Harmonized ELSA H, UKDS 5050 | Use measured body mass index from wave 8. Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Chronic disease | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | Any of the seven diseases coded 1 gives 1. Otherwise at least four zeros give 0. Leave other cases missing. |
| Loneliness | 7, 8, 9 | Harmonized ELSA H, UKDS 5050 | 1 becomes 0 and values above 1 become 1. Exclude values below 1. |

## MHAS

Harmonized MHAS D.

### Frailty index

| Measure | W3 (2012) | W4 (2015) | W5 (2018) | W6 (2021) |
|---|---|---|---|---|
| FI01 Self-rated health | `r3shlt` | `r4shlt` | `r5shlt` | `r6shlt` |
| FI02 Difficulty dressing | `r3dressa` | `r4dressa` | `r5dressa` | `r6dressa` |
| FI03 Difficulty bathing | `r3batha` | `r4batha` | `r5batha` | `r6batha` |
| FI04 Difficulty eating | `r3eata` | `r4eata` | `r5eata` | `r6eata` |
| FI05 Difficulty getting into or out of bed | `r3beda` | `r4beda` | `r5beda` | `r6beda` |
| FI06 Difficulty using the toilet | `r3toilta` | `r4toilta` | `r5toilta` | `r6toilta` |
| FI07 Difficulty managing money | `r3moneya` | `r4moneya` | `r5moneya` | `r6moneya` |
| FI08 Difficulty taking medicines | `r3medsa` | `r4medsa` | `r5medsa` | `r6medsa` |
| FI09 Difficulty shopping | `r3shopa` | `r4shopa` | `r5shopa` | `r6shopa` |
| FI10 Difficulty preparing a meal | `r3mealsa` | `r4mealsa` | `r5mealsa` | `r6mealsa` |
| FI11 Difficulty walking | `r3walk1a` | `r4walk1a` | `r5walk1a` | `r6walk1a` |
| FI12 Difficulty rising from a chair | `r3chaira` | `r4chaira` | `r5chaira` | `r6chaira` |
| FI13 Difficulty climbing several flights of stairs | `r3climsa` | `r4climsa` | `r5climsa` | `r6climsa` |
| FI14 Difficulty stooping or kneeling | `r3stoopa` | `r4stoopa` | `r5stoopa` | `r6stoopa` |
| FI15 Difficulty lifting or carrying | `r3lifta` | `r4lifta` | `r5lifta` | `r6lifta` |
| FI16 Difficulty picking up a coin | `r3dimea` | `r4dimea` | `r5dimea` | `r6dimea` |
| FI17 Difficulty raising arms | `r3armsa` | `r4armsa` | `r5armsa` | `r6armsa` |
| FI18 Hypertension | `r3hibpe` | `r4hibpe` | `r5hibpe` | `r6hibpe` |
| FI19 Diabetes | `r3diabe` | `r4diabe` | `r5diabe` | `r6diabe` |
| FI20 Cancer | `r3cancre` | `r4cancre` | `r5cancre` | `r6cancre` |
| FI21 Respiratory illness | `r3respe` | `r4respe` | `r5respe` | `r6respe` |
| FI22 Heart attack | `r3hrtatte` | `r4hrtatte` | `r5hrtatte` | `r6hrtatte` |
| FI23 Stroke | `r3stroke` | `r4stroke` | `r5stroke` | `r6stroke` |
| FI24 Arthritis | `r3arthre` | `r4arthre` | `r5arthre` | `r6arthre` |
| FI25 Depressed mood | `r3depres` | `r4depres` | `r5depres` | `r6depres` |
| FI26 Everything felt like an effort | `r3effort` | `r4effort` | `r5effort` | `r6effort` |
| FI27 Restless sleep | `r3sleepr` | `r4sleepr` | `r5sleepr` | `r6sleepr` |
| FI28 Unhappiness | `r3whappy` | `r4whappy` | `r5whappy` | `r6whappy` |
| FI29 Lack of enjoyment | `r3enlife` | `r4enlife` | `r5enlife` | `r6enlife` |

| Items present in the wave | Deficit score |
|---|---|
| FI01 | Codes 1, 2, 3, 4, 5 score 0, 0.25, 0.50, 0.75, 1 respectively. |
| FI02–FI27 | 0 scores 0 and 1 scores 1. |
| FI28–FI29 | Reverse the positive item. 0 scores 1 and 1 scores 0. |

### Cognition and eligibility

| Measure | W3 (2012) | W4 (2015) | W5 (2018) | W6 (2021) |
|---|---|---|---|---|
| C1 Immediate recall | `r3imrc8` | `r4imrc8` | `r5imrc8` | `r6imrc8` |
| C2 Delayed recall | `r3dlrc8` | `r4dlrc8` | `r5dlrc8` | `r6dlrc8` |
| C3 Date orientation | `r3mo`, `r3dy`, `r3yr` | `r4mo`, `r4dy`, `r4yr` | `r5mo`, `r5dy`, `r5yr` | `r6mo`, `r6dy`, `r6yr` |
| Education for cognitive norms | `raeducl` | `raeducl` | `raeducl` | `raeducl` |
| Interview in this wave | `inw3` | `inw4` | `inw5` | `inw6` |
| No diagnostic exclusion | — | — | — | — |

Education for cognitive norms uses the following grouping. Use groups 1, 2 and 3 as recorded. For immediate and delayed recall, use the score from 0 to 8 inclusive. For date orientation, sum correct responses for month, day of month and year. Require all parts. Each scores 0 or 1.

| Wave | Education group | Immediate recall cutoff | Delayed recall cutoff | Orientation cutoff |
|---|---|---|---|---|
| 3 | 1 | 1.6738 | 1.1962 | 1.1427 |
| 3 | 2 | 2.8183 | 2.6053 | 1.9901 |
| 3 | 3 | 2.9568 | 2.8382 | 2.2503 |
| 4 | 1 | 1.6793 | 0.7780 | 1.0405 |
| 4 | 2 | 2.7055 | 2.4571 | 1.9529 |
| 4 | 3 | 3.0183 | 2.7521 | 2.0487 |
| 5 | 1 | 1.8119 | 1.1860 | 1.5273 |
| 5 | 2 | 2.7464 | 2.3177 | 2.1106 |
| 5 | 3 | 2.9546 | 2.7398 | 2.3244 |
| 6 | 1 | 1.9805 | 1.8940 | 1.2605 |
| 6 | 2 | 2.8158 | 2.7289 | 1.9414 |
| 6 | 3 | 3.0371 | 3.0769 | 1.9987 |

### Mortality

| Measure | W4 (2015) | W5 (2018) | W6 (2021) |
|---|---|---|---|
| Interview status | `r4iwstat` | `r5iwstat` | `r6iwstat` |
| Year of death | `radyear` | `radyear` | `radyear` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Interview status | 4, 5, 6 | Harmonized MHAS D | At follow-up, codes 5 or 6 indicate death and override any living state. |
| Year of death | 4, 5, 6 | Harmonized MHAS D | If no living state is available and the year of death is at or before the nominal interval end year, assign death. |

### Engagement

| Measure | W3 (2012) | W4 (2015) | W5 (2018) |
|---|---|---|---|
| Social participation | `r3socwk` | `r4socwk` | `r5socwk` |
| Digital or remote contact | `d34i1_12` | `d34i1_15` | `d34i1_18` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Social participation | 3, 4, 5 | Harmonized MHAS D | Any weekly social activity. Keep 1 for yes and 0 for no. |
| Digital or remote contact | 3 | MHAS questionnaire, section D | Contact with relatives or friends by phone or internet. Map 1 to 1 and 2 to 0. |
| Digital or remote contact | 4, 5 | MHAS questionnaire, section D | Contact with relatives or friends by phone, computer or internet. Map 1 to 1 and 2 to 0. |

### Start-wave covariates

| Measure | W4 (2015) | W5 (2018) |
|---|---|---|
| Age in years | `r4agey` | `r5agey`, `r4agey` |
| Sex | `ragender` | `ragender` |
| Educational attainment | `raeducl` | `raeducl` |
| Married or partnered | `r4mstat` | `r5mstat` |
| Household income quartile | `h4itot` | `h5itot` |
| Employment | `r4lbrf_m` | `r5lbrf_m` |
| Smoking | `r4smokev`, `r4smoken` | `r5smokev`, `r5smoken` |
| Alcohol use | `r4drink` | `r5drink` |
| Vigorous activity | `r4vigact` | `r5vigact` |
| Body mass index category | `r4bmi` | `r5bmi` |
| Chronic disease | `r4hibpe`, `r4diabe`, `r4cancre`, `r4respe`, `r4hrtatte`, `r4stroke`, `r4arthre` | `r5hibpe`, `r5diabe`, `r5cancre`, `r5respe`, `r5hrtatte`, `r5stroke`, `r5arthre` |
| Loneliness | `r4flone` | `r5flone` |

| Measure | Wave | Data product or module | Coding |
|---|---|---|---|
| Age in years | 4 | Harmonized MHAS D | Use recorded start age. |
| Age in years | 5 | Harmonized MHAS D | Use recorded start age. If missing, use baseline age plus 3 years. |
| Sex | 4, 5 | Harmonized MHAS D | Subtract 1. Codes 1 and 2 become 0 and 1. |
| Educational attainment | 4, 5 | Harmonized MHAS D | Retain only codes 1, 2 and 3. |
| Married or partnered | 4, 5 | Harmonized MHAS D | 1, 2 or 3 becomes 1. 4, 5, 7 or 8 becomes 0. |
| Household income quartile | 4, 5 | Harmonized MHAS D | Remove negative values. Use quartiles 1–4 of nonmissing income across the matched cohort at this wave before age, country and state restrictions. Include boundary ties in the lower quartile. |
| Employment | 4, 5 | Harmonized MHAS D | Code 1 for nonworking (2, 4, 5), 2 for working (1) and 3 for retired (3). |
| Smoking | 4, 5 | Harmonized MHAS D | In order, assign 3 for current = 1, 2 for ever = 1 and current = 0, then 1 for ever = 0. |
| Alcohol use | 4, 5 | Harmonized MHAS D | Retain the wave-specific nonnegative code. |
| Vigorous activity | 4, 5 | Harmonized MHAS D | Retain the recorded indicator. |
| Body mass index category | 4, 5 | Harmonized MHAS D | Accept 10–80 kg/m². Assign 1 below 25, 2 from 25 to below 30, and 3 from 30 upwards. |
| Chronic disease | 4, 5 | Harmonized MHAS D | Any of the seven diseases coded 1 gives 1. Otherwise at least four zeros give 0. Leave other cases missing. |
| Loneliness | 4, 5 | Harmonized MHAS D | Retain the recorded indicator. |
