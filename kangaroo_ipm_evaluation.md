# Evaluation: Schaub & Kery IPM_code Repository for Kangaroo Population Modelling

## Purpose

This document evaluates the code in the [mikemeredith/IPM_code](https://github.com/mikemeredith/IPM_code) repository — companion code for *Integrated Population Models* by Michael Schaub & Marc Kery (Academic Press, 2021) — for its applicability to developing an integrated population model (IPM) for kangaroos in western New South Wales, Australia.

The target model uses:
- **Aerial survey count data** (with standard errors) as the primary observation process
- **Commercial/management harvest records** (numbers taken per region/year)
- **Environmental covariates** (rainfall, drought indices, temperature) influencing vital rates
- Models must handle **stochastic, boom-bust environments** characteristic of semi-arid Australia

## Repository Overview

The IPM_code repository contains R and JAGS code across 20 chapters (IPM_02 through IPM_21). All code is in R, using JAGS for Bayesian MCMC inference. The companion `IPMbook` R package (CRAN) provides datasets and helper functions.

The book provides a complete progression from foundational population models (Ch 2-4), through component demographic models (Ch 5-6), basic IPM construction (Ch 5-8), management applications (Ch 9-11), and detailed case studies covering diverse species and data types (Ch 12-21).

---

## Chapter-by-Chapter Relevance Assessment

### HIGHEST PRIORITY — Core building blocks

#### Chapter 4: State-Space Models for Population Counts
**Relevance: HIGH**

This chapter provides the foundational observation model for aerial survey data. It covers Gaussian state-space models that separate process error (true population dynamics) from observation error (survey imprecision), including:

- Basic state-space model structure: `Nhat[t] ~ dnorm(N[t], tau.obs)` with process model `N[t+1] ~ f(N[t], vital_rates)`
- Models incorporating **known variance estimates** from survey methodology: `tau.se[t] <- 1/var.Nhat[t]`
- Multivariate normal observation models preserving temporal correlation in survey errors
- Time-varying population growth rates (lambda)

**Why it matters for kangaroos:** Aerial survey estimates come with known standard errors derived from survey design (distance sampling, strip transects). Chapter 4's framework for feeding these known SEs directly into the observation model is exactly what is needed. The separation of process vs. observation variance is critical when survey precision varies across years and regions.

**Key files:**
- `IPM_04.3.1+2.R` — Gaussian state-space models
- `IPM_04.3.3_tr.R` — Observation error with known variance-covariance
- `IPM_04.4.1.R` — Poisson count models for productivity

---

#### Chapter 7/8: Density-Dependence and Environmental Covariates
**Relevance: HIGH**

These chapters address the modelling of vital rates as functions of both population density and environmental covariates. Key elements:

- Logistic regression for density-dependent survival
- Log-linear recruitment relationships with density effects
- Environmental covariates on vital rates (directly applicable to rainfall effects)
- Temporal random effects capturing unexplained environmental stochasticity
- Immigration rate estimation from count data
- Lognormal observation models for counts

**Why it matters for kangaroos:** Western NSW kangaroo populations are strongly driven by rainfall and drought, creating boom-bust dynamics. Fecundity and juvenile survival are both density-dependent and environmentally modulated. This chapter provides the framework for modelling `logit(survival[t]) <- alpha + beta_rain * rainfall[t] + beta_dd * N[t] + epsilon[t]`, which is the core of a stochastic-environment kangaroo model.

**Key files:**
- `IPM_08.2.1+2_tr.R` — Full density-dependent IPM with environmental covariates

---

#### Chapter 17: Elk — Harvest Data Integration
**Relevance: HIGH**

This chapter is critical given the availability of kangaroo harvest data. It covers:

- Age-at-harvest data in state-space framework
- **Hazard rate parameterisation separating hunting mortality from natural mortality**
- Radio-tracking survival data integration (optional)
- Age-structured population with multiple age classes
- Prior sensitivity analysis (Poisson vs. uniform)
- Hunter/harvester reporting rate estimation

**Why it matters for kangaroos:** Commercial kangaroo harvest is a major source of mortality that must be explicitly modelled. Chapter 17's elk framework provides the exact structure needed: total mortality partitioned into natural mortality and harvest mortality, with harvest data providing direct information about one component. The hazard-rate parameterisation (`h_total = h_natural + h_harvest`) allows clean separation. Reporting rates in the elk model translate to the known fraction of harvested kangaroos recorded in quota systems.

**Key files:**
- `IPM_17.all_tr.R` — Elk IPM with harvest, radio-tracking, and hunter survey data

---

### HIGH PRIORITY — Essential extensions

#### Chapter 5: Basic IPM Framework
**Relevance: HIGH**

Provides the canonical IPM structure that all other chapters build on:

- Two-stage (juvenile/adult) IPMs combining survival, fecundity, and count data
- Multinomial likelihoods for mark-recapture m-arrays (reference for survival structure)
- Process correlations between vital rates
- Formal integration of three data sources in a single likelihood

**Why it matters for kangaroos:** The two-stage (juvenile/adult) framework maps well to kangaroo demographics (young-at-foot vs. independent animals). Process correlations between vital rates are particularly important in stochastic environments where drought simultaneously reduces both survival and fecundity — failing to model these correlations underestimates population variability.

**Key files:**
- `IPM_05.2.R` — Basic two-stage IPM (woodchat shrike)
- `IPM_05.3.R` — Full IPM with state-space population counts
- `IPM_05.4.R` — IPM with demographic correlations

---

#### Chapter 6: Recruitment/Productivity Integration
**Relevance: HIGH**

Demonstrates integration of count-based recruitment data:

- Poisson regression for productivity
- Posterior predictive checks for model diagnostics
- Formal comparison of integrated vs. separate models (quantifying the benefit of integration)
- Nested model structures

**Why it matters for kangaroos:** Even without explicit juvenile ratio data, recruitment can be informed by the difference between successive aerial counts and known harvest offtake. Chapter 6's model comparison framework (integrated vs. partial) is valuable for justifying the IPM approach to managers and for model selection.

**Key files:**
- `IPM_06.3.R` — Model comparison demonstrating integration benefits
- `IPM_06.4.R` — Process correlations among vital rates
- `IPM_06.3_sims_tr.R` — Posterior predictive checks

---

#### Chapter 19: Grey Catbirds — Large-Scale Survey Integration
**Relevance: HIGH**

This is the most structurally analogous case study in the book:

- Combines Breeding Bird Survey (BBS) count data with MAPS capture-recapture survival data
- **Overdispersed Poisson regression for count data** with observer and station random effects
- Novice observer adjustment for survey bias
- Stratified regional analysis across multiple areas
- Population trend estimation with credible intervals

**Why it matters for kangaroos:** Kangaroo aerial surveys are structurally identical to BBS — large-scale count surveys with observer variation, detection heterogeneity, and spatial stratification. Chapter 19 shows how to handle observer effects, spatial stratification, and trend estimation at scale. While the MAPS capture-recapture component won't be directly used, the BBS count-data modelling is directly transferable.

**Key files:**
- `IPM_19.all_tr.R` — Integrated BBS + MAPS model

---

#### Chapter 20: Kestrels — Spatial and Environmental Covariates
**Relevance: MEDIUM-HIGH**

Demonstrates sophisticated environmental covariate modelling:

- Basis functions (50 knots) for spatial autocorrelation
- Environmental covariates (elevation, landscape features) on vital rates
- Site-specific survival and recruitment varying by landscape
- Handling temporal mismatch in survey timing
- Derived site-specific population growth rates (lambda)

**Why it matters for kangaroos:** Kangaroo populations across western NSW span environmental gradients (rainfall isohyets, vegetation types, soil types). Chapter 20 demonstrates incorporating landscape-level covariates into vital rate models and deriving spatially-varying population growth rates — essential for regional harvest quota setting.

**Key files:**
- `IPM_20.all_tr.R` — Kestrel IPM with spatial basis functions

---

#### Chapter 15: Black Grouse — Seasonal Structure
**Relevance: MEDIUM-HIGH**

Covers multi-season models:

- Breeding vs. non-breeding season survival separation
- Radio-tracking survival data integration
- Age-sex structure with temporal variation
- Multiple independent data source integration

**Why it matters for kangaroos:** Kangaroo populations show seasonal patterns — breeding success tied to green seasons after rainfall, elevated mortality during drought. Separating wet-season from dry-season vital rates could improve model fit in boom-bust environments.

**Key files:**
- `IPM_15.all.R` — Black grouse seasonal IPM

---

### MEDIUM PRIORITY — Management applications

#### Chapter 9: Elasticity and Sensitivity Analysis
**Relevance: MEDIUM**

Once a kangaroo IPM is fitted, these methods identify which vital rates most influence population growth. Essential for management: should effort focus on reducing adult mortality (harvest regulation), improving juvenile survival (predator control), or enhancing fecundity (habitat management)?

**Key files:** `IPM_09.2.R`, `IPM_09.3.R`, `IPM_09.4.R`

#### Chapter 10: Population Viability Analysis
**Relevance: MEDIUM**

Quasi-extinction thresholds, forward projections (15-year forecasts), management scenario comparison. Directly relevant to kangaroo harvest management and drought resilience planning. Could evaluate scenarios like "what happens to population viability if harvest quota is maintained during drought?"

**Key files:** `IPM_10.5.R`, `IPM_10.6_tr.R`

#### Chapter 11: Immigration
**Relevance: MEDIUM**

Immigration rate estimation from count data. Kangaroo populations may receive immigrants from adjoining regions, especially during drought-driven movements. Chapter 11 provides frameworks for estimating immigration when only count data are available.

**Key files:** `IPM_11.all_tr.R`

#### Chapter 16: Barn Swallows — Multi-Site Hierarchical
**Relevance: MEDIUM**

Hierarchical models across multiple study sites, variance partitioning (spatial vs. temporal), intraclass correlation coefficients. Useful if modelling multiple survey regions (management zones) across western NSW as a hierarchical structure.

**Key files:** `IPM_16.all_tr.R`

---

### LOWER PRIORITY — Less directly applicable

| Chapter | Topic | Relevance | Notes |
|---------|-------|-----------|-------|
| Ch 3 | Matrix population models | LOW-MEDIUM | Foundational but superseded by Bayesian SSMs |
| Ch 12 | Peregrine falcon (dead-recovery) | LOW | Requires banding/recovery data |
| Ch 13 | Horseshoe bat (complex age-sex) | LOW-MEDIUM | Prior sensitivity methods useful |
| Ch 14 | Hoopoe (individual heterogeneity) | LOW | Finite mixture adds unnecessary complexity |
| Ch 18 | Cormorants (multi-state CR) | LOW | Requires individual recapture data |
| Ch 21 | Black bears (spatial CR) | LOW | Requires detector array data |

---

## Recommended Model Architecture for Kangaroo IPM

Based on this evaluation, the kangaroo IPM should combine elements from Chapters 4, 5, 7/8, 17, and 19:

### 1. Process Model (from Ch 5, 7/8)
Age-structured population dynamics with two stages:

```
N_juv[t+1] = N_adult[t] * fecundity[t]
N_adult[t+1] = N_juv[t] * juv_survival[t] * (1 - h_juv[t])
             + N_adult[t] * adult_survival[t] * (1 - h_adult[t])
```

Where `h[t]` represents harvest mortality rates.

### 2. Vital Rate Models (from Ch 7/8, 17, 20)
Environmental covariate effects on natural vital rates:

```
logit(adult_survival[t]) = alpha_sa + beta_rain_sa * rainfall[t] + beta_dd_sa * N[t]/K + epsilon_sa[t]
logit(juv_survival[t])   = alpha_sj + beta_rain_sj * rainfall[t] + beta_dd_sj * N[t]/K + epsilon_sj[t]
log(fecundity[t])        = alpha_f  + beta_rain_f  * rainfall[t] + epsilon_f[t]
```

### 3. Harvest Submodel (from Ch 17)
Separation of harvest and natural mortality using hazard rates:

```
harvest_rate[t] = H[t] / N[t]    # from harvest records
total_mortality[t] = natural_mortality[t] + harvest_mortality[t]
```

### 4. Observation Model (from Ch 4, 19)
Aerial survey counts with known error structure:

```
C[t] ~ dnorm(N_total[t], tau.obs[t])
tau.obs[t] = 1 / var_survey[t]
```

### 5. Stochastic Environment (from Ch 7/8)
Temporal random effects for unexplained variation:

```
epsilon_sa[t] ~ dnorm(0, tau_sa)   # adult survival process error
epsilon_sj[t] ~ dnorm(0, tau_sj)   # juvenile survival process error
epsilon_f[t]  ~ dnorm(0, tau_f)    # fecundity process error
```

---

## Key Considerations for Western NSW

1. **Boom-bust dynamics**: Rainfall variability drives multi-year cycles. The model must allow vital rates to respond strongly to rainfall, potentially with lagged effects (vegetation response lags rainfall by months).

2. **Observation error structure**: Aerial survey sighting probability varies with vegetation cover (lower in scrubby vs. open country), aircraft type, observer fatigue, and time of day. These should enter as covariates on detection or as known variance components.

3. **Multiple species**: Red Kangaroos, Western Grey Kangaroos, and Wallaroos share the landscape. Multi-species extensions (Ch 16 framework) or separate single-species models may be needed.

4. **Harvest integration**: Commercial harvest quotas are set as a percentage of estimated population size. The harvest submodel must account for the circular dependency between estimated population and permitted harvest.

5. **Spatial structure**: Survey regions span large areas with environmental gradients. Hierarchical spatial structure (Ch 16, 20) could capture regional variation in vital rates.

6. **Data-poor survival estimates**: Without mark-recapture data, survival must be estimated from count data dynamics, harvest data constraints, and informative priors from published kangaroo studies (e.g., Caughley et al. 1984, Pople et al. 2000, Jonzen et al. 2005).

7. **Density-dependence**: Evidence suggests kangaroo fecundity is density-dependent (declining at high density), while adult survival is relatively density-independent except during severe drought.

---

## Companion File

See `kangaroo_ipm_scaffold.R` for a working R/JAGS code scaffold implementing the recommended architecture.
