# =============================================================================
# Burden analysis and population attributable risk (PAR) estimation
# =============================================================================

# --- Input data (e.g. LoF variants) -------------------------------------------
N_case     <- 15640;  # Number of cases
N_ctrl     <- 9789;   # Number of controls
N_case.dnv <- 2392;   # Number of LoFs in cases
N_ctrl.dnv <- 967;    # Number of LoFs in controls

# Synonymous variants are used as reference
N_case.ref <- 4017;   # Number of synonymous in cases
N_ctrl.ref <- 2887;   # Number of synonymous in controls

# Background mutation rate (e.g. sum of LoFs in all genes)
mu_bg_rate <- 0.05;

# --- Enrichment rate ---------------------------------------------------------
count_table <- matrix(c(N_ctrl.ref, N_ctrl.dnv, N_case.ref, N_case.dnv), nrow = 2);
result_1    <- fisher.test(count_table);

enrichment    <- result_1$estimate;
en.lower_95CI <- result_1$conf.int[1];
en.upper_95CI <- result_1$conf.int[2];
p_value       <- result_1$p.value;

# --- Population attributable risk --------------------------------------------
rate_case  <- N_case.dnv / N_case;
rate_ctrl  <- N_ctrl.dnv / N_ctrl;
delta_rate <- rate_case - rate_ctrl;

PAR        <- 1 - exp(-delta_rate);
delta_var  <- rate_case / N_case + rate_ctrl / N_ctrl;
PAR_var    <- exp(-2 * delta_rate + delta_var) * (exp(delta_var) - 1);
PAR.lower_95CI <- PAR - 1.96 * sqrt(PAR_var);
PAR.upper_95CI <- PAR + 1.96 * sqrt(PAR_var);

# --- Enrichment against the background mutation rate -------------------------
N_expected <- 2 * N_case * mu_bg_rate;
result_2   <- poisson.test(N_case.dnv, N_expected);