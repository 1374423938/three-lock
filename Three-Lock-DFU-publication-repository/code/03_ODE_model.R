# Script 03: exploratory EMPIR ODE modeling and intervention simulations.
# WARNING: the input is a cross-sectional ordinal state coordinate, not longitudinal time.
source("config/config.R")
source("code/00_utils.R")
load_required_packages(c("deSolve", "FME", "lhs", "ggplot2", "dplyr", "tidyr", "patchwork", "data.table"))
set.seed(RANDOM_SEED)
if (!RUN_ODE_MODEL) {
  message("RUN_ODE_MODEL is FALSE; ODE analysis skipped.")
  quit(save = "no", status = 0)
}
ODE_DIR <- file.path(OUTDIR, "18_ODE_modeling")
assert_file(file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_wide.tsv"), "ODE input")
obs_data <- data.table::fread(file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_wide.tsv"))
assert_columns(obs_data, c("group", "t", "E", "M", "P", "I", "R"), "ODE input")
if (nrow(obs_data) <= 4) {
  warning("The ODE is calibrated to very few ordinal group states. Treat all outputs as qualitative and hypothesis-generating.")
}
obs_t <- obs_data$t
obs_vals <- as.matrix(obs_data[, c("E", "M", "P", "I", "R")])
get_init <- function(obs_mat, row = 1) {
  c(E = unname(obs_mat[row, "E"]), M = unname(obs_mat[row, "M"]),
    P = unname(obs_mat[row, "P"]), I = unname(obs_mat[row, "I"]),
    R = unname(obs_mat[row, "R"]))
}
##############################
# 2. 定义 ODE 模型（v2: 分层 dI/dt）
##############################
H <- function(x, n = 2, K = 0.5) {
  x_safe <- pmax(x, 0)
  x_safe^n / (K^n + x_safe^n)
}

# ★ v2 模型：dI 改为分层加和式
# a71*H(E)     → Lock 1 单独驱动炎症（早期）
# a72*H(E*M)   → Lock 1+2 协同放大（中期）
# a73*H(E*M*P) → 三锁完全闭合的非线性放大（慢性期）
three_lock_ode <- function(t, state, parms) {
  E <- state["E"]; M <- state["M"]; P <- state["P"]
  I <- state["I"]; R <- state["R"]
  T1 <- parms["T1"]; T2 <- parms["T2"]; T3 <- parms["T3"]
  Ti <- parms["Ti"]; Tr <- parms["Tr"]
  
  dE <- (parms["D"] + parms["a1"]*H(I) + parms["a2"]*H(M)) * (1 - E) -
    (parms["c1"] + T1) * E
  dM <- (parms["a3"]*H(E) + parms["a4"]*H(P)) * (1 - M) -
    (parms["c2"] + T2) * M
  dP <- (parms["a5"]*H(M) + parms["a6"]*H(E)) * (1 - P) -
    (parms["c3"] + T3) * P
  
  # ★ 分层加和式 dI/dt
  dI <- (parms["a71"]*H(E) +
           parms["a72"]*H(E*M) +
           parms["a73"]*H(E*M*P)) * (1 - I) -
    (parms["c4"] + Ti) * I - parms["r2"]*H(R)*I
  
  dR <- (parms["b0"] + parms["b1"]*(1 - H(I)) + Tr) * (1 - R) -
    parms["c5"] * R
  
  list(c(dE = unname(dE), dM = unname(dM), dP = unname(dP),
         dI = unname(dI), dR = unname(dR)))
}

##############################
# 3. 参数空间定义（v2: a7 → a71, a72, a73）
##############################
par_names <- c("D","a1","a2","a3","a4","a5","a6",
               "a71","a72","a73",
               "c1","c2","c3","c4","c5","b0","b1","r2")

par_lower <- c(D=0.01, a1=0.05, a2=0.05, a3=0.05, a4=0.05,
               a5=0.05, a6=0.05,
               a71=0.01, a72=0.01, a73=0.01,
               c1=0.05, c2=0.05, c3=0.05, c4=0.05, c5=0.05,
               b0=0.01, b1=0.05, r2=0.01)

par_upper <- c(D=0.8, a1=2.0, a2=2.0, a3=2.0, a4=2.0,
               a5=2.0, a6=2.0,
               a71=2.0, a72=2.0, a73=3.0,
               c1=1.5, c2=1.5, c3=1.5, c4=1.5, c5=1.5,
               b0=0.5, b1=2.0, r2=1.5)

##############################
# 4. LHS 采样 + 参数筛选
##############################
N_SAMPLES <- ODE_N_SAMPLES   # 参数多了 2 个，采样数增加
N_TOP <- ODE_N_TOP

lhs_mat <- randomLHS(N_SAMPLES, length(par_names))
colnames(lhs_mat) <- par_names
par_samples <- sweep(lhs_mat, 2, par_upper - par_lower, "*")
par_samples <- sweep(par_samples, 2, par_lower, "+")

eval_model <- function(par_vec) {
  parms <- c(par_vec, T1 = 0, T2 = 0, T3 = 0, Ti = 0, Tr = 0)
  init  <- get_init(obs_vals, row = 1)
  out <- tryCatch({
    ode(y = init, times = obs_t, func = three_lock_ode, parms = parms,
        method = "lsoda", rtol = 1e-4, atol = 1e-4)
  }, error = function(e) NULL,
  warning = function(w) {
    tryCatch(suppressWarnings(
      ode(y = init, times = obs_t, func = three_lock_ode, parms = parms,
          method = "lsoda", rtol = 1e-3, atol = 1e-3)
    ), error = function(e) NULL)
  })
  if (is.null(out) || nrow(out) != length(obs_t)) return(Inf)
  pred <- out[, c("E","M","P","I","R")]
  weights <- c(E = 1, M = 1, P = 1, I = 2, R = 2)
  sse <- sum(sweep((pred - obs_vals)^2, 2, weights, "*"))
  return(sse)
}

message("正在评估 ", N_SAMPLES, " 组参数（v2 分层模型）...")
sse_vec <- numeric(N_SAMPLES)
for (i in 1:N_SAMPLES) {
  sse_vec[i] <- eval_model(par_samples[i, ])
  if (i %% 1000 == 0) message("  已完成 ", i, "/", N_SAMPLES)
}

message("有效 SSE 数: ", sum(is.finite(sse_vec)))
message("最小 SSE: ", round(min(sse_vec[is.finite(sse_vec)]), 4))

valid_idx <- which(is.finite(sse_vec))
if (length(valid_idx) < 10) {
  warning("有效参数集不足 10 个，请检查参数范围或模型结构。")
}
top_idx   <- valid_idx[order(sse_vec[valid_idx])][1:min(N_TOP, length(valid_idx))]
top_pars  <- as.data.frame(par_samples[top_idx, ])
top_pars$SSE  <- sse_vec[top_idx]
top_pars$rank <- 1:nrow(top_pars)

save_tbl_txt(top_pars, file.path(ODE_DIR, "LHS_top_parameter_sets_v2.txt"))

best_par <- as.numeric(par_samples[top_idx[1], ])
names(best_par) <- par_names
message("最优参数集 SSE = ", round(sse_vec[top_idx[1]], 4))
message("最优参数：")
print(round(best_par, 4))

##############################
# 5. 最优参数集拟合可视化
##############################
parms_best <- c(best_par, T1 = 0, T2 = 0, T3 = 0, Ti = 0, Tr = 0)
init_best  <- get_init(obs_vals, row = 1)
t_fine <- seq(0, max(obs_t), length.out = 200)

out_best <- as.data.frame(ode(y = init_best, times = t_fine,
                              func = three_lock_ode, parms = parms_best,
                              method = "lsoda", rtol = 1e-4, atol = 1e-4))

out_long <- out_best %>%
  pivot_longer(cols = c(E, M, P, I, R), names_to = "variable", values_to = "value")

save_tbl_txt(out_best, file.path(ODE_DIR, "ODE_model_fit_timecourse.tsv"))
save_tbl_txt(obs_data, file.path(ODE_DIR, "ODE_observed_ordinal_states.tsv"))

obs_long <- obs_data %>%
  select(t, E, M, P, I, R) %>%
  pivot_longer(cols = c(E, M, P, I, R), names_to = "variable", values_to = "value")

var_colors <- c(E = "#E64B35", M = "#4DBBD5", P = "#00A087",
                I = "#F39B7F", R = "#3C5488")

p_fit <- ggplot(out_long, aes(x = time, y = value, color = variable)) +
  geom_line(linewidth = 1) +
  geom_point(data = obs_long, aes(x = t, y = value, color = variable),
             size = 3, shape = 16) +
  scale_color_manual(values = var_colors) +
  theme_pub +
  labs(x = "Ordinal state coordinate (FS -> DFS -> DFU -> DFUH)",
       y = "Normalized score (0-1)", color = "Variable",
       title = "EMPIR v2 model fit (hierarchical inflammation)") +
  annotate("text", x = 0, y = 0.02,
           label = paste0("SSE = ", round(sse_vec[top_idx[1]], 4)),
           hjust = 0, size = 4)

save_plot3(p_fit, file.path(ODE_DIR, "ODE_fit_best_parameter_v2"), w = 10, h = 7)

p_fit_facet <- ggplot(out_long, aes(x = time, y = value)) +
  geom_line(aes(color = variable), linewidth = 1) +
  geom_point(data = obs_long, aes(x = t, y = value), size = 3, shape = 16) +
  facet_wrap(~ variable, nrow = 1, scales = "free_y") +
  scale_color_manual(values = var_colors) +
  theme_pub + theme(legend.position = "none") +
  labs(x = "Model state coordinate", y = "Score",
       title = "EMPIR v2 dynamics: model vs data")

save_plot3(p_fit_facet, file.path(ODE_DIR, "ODE_fit_facet_v2"), w = 20, h = 5)

##############################
# 6. Ensemble 不确定性带
##############################
ensemble_list <- list()
for (i in 1:nrow(top_pars)) {
  pvec <- as.numeric(top_pars[i, par_names])
  names(pvec) <- par_names
  p_all <- c(pvec, T1 = 0, T2 = 0, T3 = 0, Ti = 0, Tr = 0)
  init_i <- get_init(obs_vals, row = 1)
  out_i <- tryCatch({
    as.data.frame(ode(y = init_i, times = t_fine, func = three_lock_ode,
                      parms = p_all, method = "lsoda", rtol = 1e-4, atol = 1e-4))
  }, error = function(e) NULL,
  warning = function(w) {
    tryCatch(suppressWarnings(
      as.data.frame(ode(y = init_i, times = t_fine, func = three_lock_ode,
                        parms = p_all, method = "lsoda", rtol = 1e-3, atol = 1e-3))
    ), error = function(e) NULL)
  })
  if (!is.null(out_i)) {
    out_i$par_set <- i
    ensemble_list[[i]] <- out_i
  }
}
ensemble_df <- bind_rows(ensemble_list)

ensemble_summary <- ensemble_df %>%
  pivot_longer(cols = c(E, M, P, I, R), names_to = "variable", values_to = "value") %>%
  group_by(time, variable) %>%
  summarise(median = median(value),
            q025 = quantile(value, 0.025),
            q975 = quantile(value, 0.975), .groups = "drop")

save_tbl_txt(ensemble_summary, file.path(ODE_DIR, "ODE_parameter_set_envelope.tsv"))

p_ensemble <- ggplot(ensemble_summary, aes(x = time)) +
  geom_ribbon(aes(ymin = q025, ymax = q975, fill = variable), alpha = 0.2) +
  geom_line(aes(y = median, color = variable), linewidth = 1) +
  geom_point(data = obs_long, aes(x = t, y = value, color = variable),
             size = 3, shape = 16) +
  scale_color_manual(values = var_colors) +
  scale_fill_manual(values = var_colors) +
  theme_pub +
  labs(x = "Model state coordinate", y = "Score",
       title = paste0("EMPIR v2 ensemble (top ", nrow(top_pars), " sets, 95% parameter-set envelope)"))

save_plot3(p_ensemble, file.path(ODE_DIR, "ODE_ensemble_uncertainty_v2"), w = 10, h = 7)

##############################
# 7. 干预模拟
##############################
T_STRENGTH <- ODE_TREATMENT_STRENGTH
scenarios <- list(
  "No treatment"         = c(T1=0, T2=0, T3=0, Ti=0, Tr=0),
  "T1 only (microenv)"   = c(T1=T_STRENGTH, T2=0, T3=0, Ti=0, Tr=0),
  "T2 only (metabolic)"  = c(T1=0, T2=T_STRENGTH, T3=0, Ti=0, Tr=0),
  "T3 only (epigenetic)" = c(T1=0, T2=0, T3=T_STRENGTH, Ti=0, Tr=0),
  "T1+T2 (microenv+met)" = c(T1=T_STRENGTH, T2=T_STRENGTH, T3=0, Ti=0, Tr=0),
  "T2+T3 (met+epi)"      = c(T1=0, T2=T_STRENGTH, T3=T_STRENGTH, Ti=0, Tr=0),
  "T1+T3 (microenv+epi)" = c(T1=T_STRENGTH, T2=0, T3=T_STRENGTH, Ti=0, Tr=0),
  "T1+T2+T3 (triple)"    = c(T1=T_STRENGTH, T2=T_STRENGTH, T3=T_STRENGTH, Ti=0, Tr=0),
  "Anti-inflam (Ti)"      = c(T1=0, T2=0, T3=0, Ti=T_STRENGTH, Tr=0),
  "Triple + Ti + Tr"      = c(T1=T_STRENGTH, T2=T_STRENGTH, T3=T_STRENGTH,
                              Ti=T_STRENGTH*0.5, Tr=T_STRENGTH*0.3)
)

initial_conditions_runtime <- data.frame(
  source = "First ordinal state in ODE_EMPIR_wide.tsv",
  E0 = unname(init_best["E"]), M0 = unname(init_best["M"]),
  P0 = unname(init_best["P"]), I0 = unname(init_best["I"]), R0 = unname(init_best["R"])
)
save_tbl_txt(initial_conditions_runtime, file.path(ODE_DIR, "initial_conditions_runtime.tsv"))

scenario_table_runtime <- dplyr::bind_rows(lapply(names(scenarios), function(nm) {
  data.frame(scenario = nm, as.list(scenarios[[nm]]), stringsAsFactors = FALSE)
}))
scenario_table_runtime$treatment_start <- ODE_TREATMENT_START
scenario_table_runtime$treatment_strength_base <- ODE_TREATMENT_STRENGTH
save_tbl_txt(scenario_table_runtime, file.path(ODE_DIR, "simulation_scenarios_runtime.tsv"))

parameter_bounds_runtime <- data.frame(
  parameter = par_names, lower_bound = unname(par_lower), upper_bound = unname(par_upper),
  parameter_origin = "Exploratory search bound specified in code; not a literature-derived confidence interval"
)
save_tbl_txt(parameter_bounds_runtime, file.path(ODE_DIR, "parameter_search_bounds.tsv"))

t_sim <- seq(0, 5, length.out = 300)
t_treat_start <- ODE_TREATMENT_START

sim_results <- list()
for (sc_name in names(scenarios)) {
  sc_T <- scenarios[[sc_name]]
  
  parms_pre <- c(best_par, T1=0, T2=0, T3=0, Ti=0, Tr=0)
  t_pre <- t_sim[t_sim <= t_treat_start]
  out_pre <- tryCatch({
    as.data.frame(ode(y = init_best, times = t_pre,
                      func = three_lock_ode, parms = parms_pre,
                      method = "lsoda", rtol = 1e-4, atol = 1e-4))
  }, error = function(e) NULL)
  
  if (is.null(out_pre)) next
  
  state_at_treat <- as.numeric(out_pre[nrow(out_pre), c("E","M","P","I","R")])
  names(state_at_treat) <- c("E","M","P","I","R")
  
  parms_post <- c(best_par, sc_T)
  t_post <- t_sim[t_sim >= t_treat_start]
  out_post <- tryCatch({
    as.data.frame(ode(y = state_at_treat, times = t_post,
                      func = three_lock_ode, parms = parms_post,
                      method = "lsoda", rtol = 1e-4, atol = 1e-4))
  }, error = function(e) NULL)
  
  if (is.null(out_post)) next
  
  out_full <- rbind(out_pre, out_post[-1, ])
  out_full$scenario <- sc_name
  sim_results[[sc_name]] <- out_full
}

sim_all <- bind_rows(sim_results)
save_tbl_txt(sim_all, file.path(ODE_DIR, "ODE_intervention_timecourses.tsv"))
sim_long <- sim_all %>%
  pivot_longer(cols = c(E, M, P, I, R), names_to = "variable", values_to = "value")

p_IR <- ggplot(sim_long %>% filter(variable %in% c("I","R")),
               aes(x = time, y = value, color = scenario)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = t_treat_start, linetype = "dashed", color = "grey50") +
  annotate("text", x = t_treat_start + 0.05, y = 0.95, label = "Treatment start",
           hjust = 0, size = 3, color = "grey50") +
  facet_wrap(~ variable, ncol = 2) +
  theme_pub +
  labs(x = "Model state coordinate", y = "Score",
       title = "EMPIR v2: Intervention simulation (I and R)") +
  theme(legend.position = "bottom", legend.text = element_text(size = 9))

save_plot3(p_IR, file.path(ODE_DIR, "intervention_I_R_comparison_v2"), w = 14, h = 7)

p_sim_all <- ggplot(sim_long, aes(x = time, y = value, color = scenario)) +
  geom_line(linewidth = 0.6, alpha = 0.8) +
  geom_vline(xintercept = t_treat_start, linetype = "dashed", color = "grey50") +
  facet_wrap(~ variable, nrow = 1) +
  theme_pub +
  labs(x = "Model state coordinate", y = "Score",
       title = "EMPIR v2: All variables under different interventions") +
  theme(legend.position = "bottom", legend.text = element_text(size = 8))

save_plot3(p_sim_all, file.path(ODE_DIR, "intervention_all_variables_v2"), w = 25, h = 7)

no_treat_endpoint <- sim_all %>%
  filter(scenario == "No treatment", time == max(time))

sim_endpoint <- sim_all %>%
  group_by(scenario) %>%
  filter(time == max(time)) %>%
  ungroup() %>%
  select(scenario, E, M, P, I, R) %>%
  mutate(I_reduction = no_treat_endpoint$I - I,
         R_increase  = R - no_treat_endpoint$R)

save_tbl_txt(sim_endpoint, file.path(ODE_DIR, "intervention_endpoint_summary_v2.txt"))

##############################
# 8. 早期 vs 晚期干预对比
##############################
treat_times <- c(0.5, 1.0, 1.5, 2.0, 2.5)
triple_T <- c(T1=T_STRENGTH, T2=T_STRENGTH, T3=T_STRENGTH, Ti=0, Tr=0)

timing_results <- list()
for (tt in treat_times) {
  parms_pre <- c(best_par, T1=0, T2=0, T3=0, Ti=0, Tr=0)
  t_pre  <- t_sim[t_sim <= tt]
  t_post <- t_sim[t_sim >= tt]
  
  out_pre <- tryCatch({
    as.data.frame(ode(y = init_best, times = t_pre,
                      func = three_lock_ode, parms = parms_pre,
                      method = "lsoda", rtol = 1e-4, atol = 1e-4))
  }, error = function(e) NULL)
  if (is.null(out_pre)) next
  
  state_tt <- as.numeric(out_pre[nrow(out_pre), c("E","M","P","I","R")])
  names(state_tt) <- c("E","M","P","I","R")
  
  parms_post <- c(best_par, triple_T)
  out_post <- tryCatch({
    as.data.frame(ode(y = state_tt, times = t_post,
                      func = three_lock_ode, parms = parms_post,
                      method = "lsoda", rtol = 1e-4, atol = 1e-4))
  }, error = function(e) NULL)
  if (is.null(out_post)) next
  
  out_full <- rbind(out_pre, out_post[-1, ])
  out_full$treat_start <- paste0("t=", tt)
  timing_results[[as.character(tt)]] <- out_full
}

timing_all <- bind_rows(timing_results)
save_tbl_txt(timing_all, file.path(ODE_DIR, "ODE_treatment_timing_timecourses.tsv"))
timing_long <- timing_all %>%
  pivot_longer(cols = c(E, M, P, I, R), names_to = "variable", values_to = "value")

p_timing <- ggplot(timing_long %>% filter(variable %in% c("I","R")),
                   aes(x = time, y = value, color = treat_start)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ variable, ncol = 2) +
  theme_pub +
  labs(x = "Model state coordinate", y = "Score", color = "Treatment start",
       title = "EMPIR v2: Triple-lock intervention — early vs late")

save_plot3(p_timing, file.path(ODE_DIR, "timing_early_vs_late_v2"), w = 14, h = 7)

##############################
# 9. 局部敏感性分析
##############################
message("正在进行局部敏感性分析（v2）...")

model_fme <- function(parms_vec) {
  parms <- c(parms_vec, T1=0, T2=0, T3=0, Ti=0, Tr=0)
  init  <- get_init(obs_vals, row = 1)
  out <- as.data.frame(ode(y = init, times = obs_t, func = three_lock_ode,
                           parms = parms, method = "lsoda",
                           rtol = 1e-4, atol = 1e-4))
  out[, c("time","E","M","P","I","R")]
}

sens <- sensFun(func = model_fme, parms = best_par,
                sensvar = c("E","M","P","I","R"), varscale = 1)
sens_summary <- summary(sens)
save_tbl_txt(as.data.frame(sens_summary),
             file.path(ODE_DIR, "sensitivity_local_summary_v2.txt"))

sens_df <- as.data.frame(sens)
sens_long <- sens_df %>%
  pivot_longer(cols = all_of(par_names), names_to = "param", values_to = "sens_value")
save_tbl_txt(sens_long, file.path(ODE_DIR, "ODE_local_sensitivity_detailed.tsv"))

# I 的敏感性
sens_I <- sens_long %>% filter(var == "I") %>%
  group_by(param) %>%
  summarise(mean_sens = mean(abs(sens_value)), .groups = "drop") %>%
  arrange(desc(mean_sens))

# R 的敏感性
sens_R <- sens_long %>% filter(var == "R") %>%
  group_by(param) %>%
  summarise(mean_sens = mean(abs(sens_value)), .groups = "drop") %>%
  arrange(desc(mean_sens))

p_sens_I <- ggplot(sens_I, aes(x = reorder(param, mean_sens), y = mean_sens)) +
  geom_col(fill = "#F39B7F") + coord_flip() +
  theme_pub + labs(x = NULL, y = "Mean |sensitivity|",
                   title = "v2: Parameter sensitivity for I (pro-inflammatory)")

p_sens_R <- ggplot(sens_R, aes(x = reorder(param, mean_sens), y = mean_sens)) +
  geom_col(fill = "#3C5488") + coord_flip() +
  theme_pub + labs(x = NULL, y = "Mean |sensitivity|",
                   title = "v2: Parameter sensitivity for R (repair)")

p_sens_both <- p_sens_I | p_sens_R
save_plot3(p_sens_both, file.path(ODE_DIR, "sensitivity_I_R_barplot_v2"), w = 14, h = 7)

##############################
# 10. 全局敏感性：LHS PRCC
##############################
message("正在计算 LHS 偏秩相关（v2）...")

lhs_output <- matrix(NA, nrow = N_SAMPLES, ncol = 2,
                     dimnames = list(NULL, c("I_final","R_final")))

for (i in 1:N_SAMPLES) {
  pvec <- par_samples[i, ]
  parms_i <- c(pvec, T1=0, T2=0, T3=0, Ti=0, Tr=0)
  init_i  <- get_init(obs_vals, row = 1)
  out_i <- tryCatch({
    as.data.frame(ode(y = init_i, times = c(0, 3), func = three_lock_ode,
                      parms = parms_i, method = "lsoda",
                      rtol = 1e-4, atol = 1e-4))
  }, error = function(e) NULL,
  warning = function(w) {
    tryCatch(suppressWarnings(
      as.data.frame(ode(y = init_i, times = c(0, 3), func = three_lock_ode,
                        parms = parms_i, method = "lsoda",
                        rtol = 1e-3, atol = 1e-3))
    ), error = function(e) NULL)
  })
  if (!is.null(out_i) && nrow(out_i) >= 2) {
    lhs_output[i, "I_final"] <- out_i[2, "I"]
    lhs_output[i, "R_final"] <- out_i[2, "R"]
  }
  if (i %% 2000 == 0) message("  PRCC: ", i, "/", N_SAMPLES)
}

valid <- complete.cases(lhs_output)
message("有效 LHS 输出: ", sum(valid), "/", N_SAMPLES)

lhs_valid_pars <- as.data.frame(par_samples[valid, ])
lhs_valid_out  <- as.data.frame(lhs_output[valid, ])

partial_rank_correlation <- function(parameter_data, outcome, target_parameter) {
  ranked_parameters <- as.data.frame(lapply(parameter_data, rank))
  ranked_outcome <- rank(outcome)
  other_parameters <- setdiff(colnames(ranked_parameters), target_parameter)
  if (length(other_parameters) == 0) {
    return(stats::cor(ranked_parameters[[target_parameter]], ranked_outcome))
  }
  covariates <- ranked_parameters[, other_parameters, drop = FALSE]
  target_data <- cbind(response = ranked_parameters[[target_parameter]], covariates)
  outcome_data <- cbind(response = ranked_outcome, covariates)
  target_residuals <- stats::residuals(stats::lm(response ~ ., data = target_data))
  outcome_residuals <- stats::residuals(stats::lm(response ~ ., data = outcome_data))
  stats::cor(target_residuals, outcome_residuals)
}

prcc_I <- sapply(par_names, function(pn) {
  partial_rank_correlation(lhs_valid_pars[, par_names, drop = FALSE], lhs_valid_out$I_final, pn)
})
prcc_R <- sapply(par_names, function(pn) {
  partial_rank_correlation(lhs_valid_pars[, par_names, drop = FALSE], lhs_valid_out$R_final, pn)
})

prcc_df <- data.frame(parameter = par_names, PRCC_I = prcc_I, PRCC_R = prcc_R)
save_tbl_txt(prcc_df, file.path(ODE_DIR, "PRCC_global_sensitivity_v2.txt"))

prcc_long <- prcc_df %>%
  pivot_longer(cols = c(PRCC_I, PRCC_R), names_to = "output", values_to = "PRCC") %>%
  mutate(output = ifelse(output == "PRCC_I", "I (pro-inflammatory)", "R (repair)"))

p_prcc <- ggplot(prcc_long, aes(x = reorder(parameter, abs(PRCC)),
                                y = PRCC, fill = output)) +
  geom_col(position = "dodge", width = 0.7) +
  coord_flip() +
  geom_hline(yintercept = c(-0.3, 0.3), linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("I (pro-inflammatory)" = "#F39B7F",
                               "R (repair)" = "#3C5488")) +
  theme_pub +
  labs(x = NULL, y = "Partial Rank Correlation Coefficient",
       fill = "Output variable",
       title = "EMPIR v2: Global sensitivity (PRCC)") +
  theme(legend.position = "bottom")

save_plot3(p_prcc, file.path(ODE_DIR, "PRCC_global_sensitivity_barplot_v2"), w = 10, h = 8)

##############################
# 11. Profile Likelihood 参数辨识性分析
##############################
# ★ v2.1 修复：
#   - 移除 SSE_min + 3.84 卡方阈值（20 观测-18 参数仅 2 残差自由度，
#     大样本渐近 chi-squared 近似完全不成立）
#   - 改用 SSE_max/SSE_min 比值 + 曲线形状联合判定辨识性
#   - facet_wrap(scales="free") 让每个子图独立 Y 轴，展示真实 Profile 形状
#   - 新增归一化版本（SSE/SSE_min）便于跨参数比较
##############################
message("========== 开始 Profile Likelihood 分析 ==========")

# ---------- 11a. Profile 扫描（计算部分不变）----------
profile_one_point <- function(fix_idx, fix_val, init_pars, lower, upper) {
  free_idx   <- setdiff(1:length(init_pars), fix_idx)
  free_init  <- init_pars[free_idx]
  free_lower <- lower[free_idx]
  free_upper <- upper[free_idx]
  
  obj_fn <- function(free_pars) {
    full_pars <- numeric(length(init_pars))
    names(full_pars) <- names(init_pars)
    full_pars[fix_idx]  <- fix_val
    full_pars[free_idx] <- free_pars
    eval_model(full_pars)
  }
  
  res <- tryCatch({
    optim(free_init, obj_fn, method = "L-BFGS-B",
          lower = free_lower, upper = free_upper,
          control = list(maxit = 200, factr = 1e10))
  }, error = function(e) list(value = Inf))
  
  return(res$value)
}

N_PROFILE_PTS <- 30

profile_results <- list()
for (p_idx in 1:length(par_names)) {
  pname <- par_names[p_idx]
  message("  Profile Likelihood: ", pname, " (", p_idx, "/", length(par_names), ")")
  
  p_best  <- best_par[p_idx]
  scan_lo <- max(par_lower[p_idx], p_best * 0.2)
  scan_hi <- min(par_upper[p_idx], p_best * 5.0)
  if (scan_hi - scan_lo < 1e-6) {
    scan_lo <- par_lower[p_idx]
    scan_hi <- par_upper[p_idx]
  }
  scan_vals <- seq(scan_lo, scan_hi, length.out = N_PROFILE_PTS)
  
  sse_profile <- numeric(N_PROFILE_PTS)
  for (j in 1:N_PROFILE_PTS) {
    sse_profile[j] <- profile_one_point(
      fix_idx = p_idx, fix_val = scan_vals[j],
      init_pars = best_par, lower = par_lower, upper = par_upper
    )
  }
  
  profile_results[[pname]] <- data.frame(
    parameter = pname,
    value     = scan_vals,
    SSE       = sse_profile,
    stringsAsFactors = FALSE
  )
}

profile_all <- bind_rows(profile_results)
save_tbl_txt(profile_all, file.path(ODE_DIR, "profile_likelihood_raw.txt"))

# ---------- 11b. 辨识性判定（SSE 比值法）----------
# 基于相对 SSE 变化幅度而非绝对卡方阈值
# 判定标准：
#   SSE_max/SSE_min > 2.0  且曲线为 U 形 → Well identifiable
#   SSE_max/SSE_min > 1.3                  → Partially identifiable
#   SSE_max/SSE_min > 1.05                 → Weakly constrained
#   SSE_max/SSE_min ≤ 1.05                 → Non-identifiable（SSE 变化 <5%）

best_sse <- sse_vec[top_idx[1]]
# 视觉参考阈值：SSE_min 的 1.5 倍（50% 增量），仅做图形参考，不做严格推断
best_sse_pl     <- min(profile_all$SSE[is.finite(profile_all$SSE)])
threshold_visual <- best_sse_pl * 1.5

message("Profile SSE 全局最小值: ", round(best_sse_pl, 6))
message("视觉参考阈值 (1.5x):   ", round(threshold_visual, 6))

identifiability_summary <- data.frame(
  parameter    = par_names,
  best_value   = best_par,
  reference_lower     = NA_real_,
  reference_upper     = NA_real_,
  SSE_ratio    = NA_real_,
  identifiable = NA_character_,
  stringsAsFactors = FALSE
)

for (p_idx in 1:length(par_names)) {
  pname <- par_names[p_idx]
  pdata <- profile_results[[pname]]
  pdata <- pdata[is.finite(pdata$SSE), ]
  
  if (nrow(pdata) < 5) {
    identifiability_summary$identifiable[p_idx] <- "Insufficient data"
    next
  }
  
  sse_min_p <- min(pdata$SSE)
  sse_max_p <- max(pdata$SSE)
  ratio_p   <- sse_max_p / sse_min_p
  identifiability_summary$SSE_ratio[p_idx] <- ratio_p
  
  # 曲线形状判断：最小值在中间（U 形）vs 边缘（单调）
  min_idx <- which.min(pdata$SSE)
  n_pts   <- nrow(pdata)
  shape   <- ifelse(min_idx <= 3 || min_idx >= n_pts - 2,
                    "monotonic", "valley")
  
  # 辨识性判定
  if (ratio_p > 2.0 && shape == "valley") {
    ident <- "Well identifiable"
  } else if (ratio_p > 1.3) {
    ident <- "Partially identifiable"
  } else if (ratio_p > 1.05) {
    ident <- "Weakly constrained"
  } else {
    ident <- "Non-identifiable"
  }
  identifiability_summary$identifiable[p_idx] <- ident
  
  # Exploratory reference interval: values below 1.5 x SSE_min; not a 95% confidence interval
  within_ci <- pdata$value[pdata$SSE <= threshold_visual]
  if (length(within_ci) > 0 && length(within_ci) < nrow(pdata)) {
    identifiability_summary$reference_lower[p_idx] <- min(within_ci)
    identifiability_summary$reference_upper[p_idx] <- max(within_ci)
  } else {
    # 全部在阈值内 → 不可约束，报扫描范围
    identifiability_summary$reference_lower[p_idx] <- min(pdata$value)
    identifiability_summary$reference_upper[p_idx] <- max(pdata$value)
  }
}

message("\n=== 参数辨识性汇总（SSE 比值法）===")
print(identifiability_summary)
save_tbl_txt(identifiability_summary, file.path(ODE_DIR, "parameter_identifiability.txt"))

# ---------- 11c. Figure S3：Profile Likelihood 图（free Y 轴）----------
p_profile <- ggplot(profile_all %>% filter(is.finite(SSE)),
                    aes(x = value, y = SSE)) +
  geom_line(linewidth = 0.8, color = "#4DBBD5") +
  geom_point(size = 0.8, color = "#4DBBD5") +
  geom_hline(yintercept = threshold_visual, linetype = "dashed",
             color = "red", linewidth = 0.5) +
  geom_hline(yintercept = best_sse_pl, linetype = "dotted",
             color = "grey40", linewidth = 0.4) +
  facet_wrap(~ parameter, scales = "free", ncol = 4) +
  theme_pub +
  theme(strip.text = element_text(size = 10)) +
  labs(x = "Parameter value", y = "SSE (re-optimized)",
       title = "Profile Likelihood Analysis (EMPIR v2)",
       subtitle = paste0("Grey dotted: SSE_min = ", round(best_sse_pl, 4),
                         ";  Red dashed: 1.5 x SSE_min = ",
                         round(threshold_visual, 4)))

save_plot3(p_profile, file.path(ODE_DIR, "FigS3_profile_likelihood"), w = 16, h = 14)

# ---------- 11d. 归一化 Profile 图（SSE / SSE_min）----------
profile_norm <- profile_all %>%
  filter(is.finite(SSE)) %>%
  mutate(SSE_ratio = SSE / best_sse_pl)

p_profile_norm <- ggplot(profile_norm, aes(x = value, y = SSE_ratio)) +
  geom_line(linewidth = 0.8, color = "#4DBBD5") +
  geom_point(size = 0.8, color = "#4DBBD5") +
  geom_hline(yintercept = 1.0, linetype = "dotted",
             color = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = 1.5, linetype = "dashed",
             color = "red", linewidth = 0.5) +
  facet_wrap(~ parameter, scales = "free_x", ncol = 4) +
  theme_pub +
  theme(strip.text = element_text(size = 10)) +
  labs(x = "Parameter value",
       y = expression(SSE / SSE[min]),
       title = "Profile Likelihood — normalized (EMPIR v2)",
       subtitle = "Red dashed: 50% SSE increase threshold") +
  coord_cartesian(ylim = c(0.95, NA))

save_plot3(p_profile_norm,
           file.path(ODE_DIR, "FigS3_profile_likelihood_normalized"), w = 16, h = 14)

# ---------- 11e. 辨识性 SSE 比值柱状图 ----------
ident_colors <- c("Well identifiable"      = "#00A087",
                  "Partially identifiable"  = "#F39B7F",
                  "Weakly constrained"      = "#FCBF49",
                  "Non-identifiable"        = "#999999",
                  "Insufficient data"       = "#CCCCCC")

p_ident_bar <- ggplot(identifiability_summary %>% filter(!is.na(SSE_ratio)),
                      aes(x = reorder(parameter, SSE_ratio),
                          y = SSE_ratio, fill = identifiable)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = c(1.05, 1.3, 2.0),
             linetype = c("dotted","dashed","solid"),
             color = "grey50", linewidth = 0.4) +
  scale_fill_manual(values = ident_colors) +
  coord_flip() +
  theme_pub +
  labs(x = NULL,
       y = expression(SSE[max] / SSE[min]),
       fill = "Identifiability",
       title = "EMPIR v2: Parameter identifiability (SSE ratio)") +
  annotate("text", x = 0.5, y = 1.05, label = "5%",  size = 3, hjust = -0.2) +
  annotate("text", x = 0.5, y = 1.3,  label = "30%", size = 3, hjust = -0.2) +
  annotate("text", x = 0.5, y = 2.0,  label = "100%",size = 3, hjust = -0.2)

save_plot3(p_ident_bar, file.path(ODE_DIR, "parameter_identifiability_barplot"), w = 10, h = 8)

##############################
# 12. Output parameter table with exploratory reference intervals and identifiability labels
##############################
best_par_df <- data.frame(
  parameter   = par_names,
  description = c("Basal damage input (diabetes)",
                  "I -> E feedback", "M -> E feedback",
                  "E -> M activation", "P -> M maintenance",
                  "M -> P activation", "E -> P direct",
                  "E alone -> I (single-lock)",
                  "E*M -> I (dual-lock synergy)",
                  "E*M*P -> I (triple-lock amplification)",
                  "E decay", "M decay", "P decay", "I decay", "R decay",
                  "R basal production", "I suppression releases R",
                  "R suppresses I"),
  best_value  = round(best_par, 4),
  reference_lower    = round(identifiability_summary$reference_lower, 4),
  reference_upper    = round(identifiability_summary$reference_upper, 4),
  SSE_ratio   = round(identifiability_summary$SSE_ratio, 4),
  identifiable = identifiability_summary$identifiable,
  lower_bound = par_lower,
  upper_bound = par_upper,
  stringsAsFactors = FALSE
)

save_tbl_txt(best_par_df, file.path(ODE_DIR, "model_parameters_v2_with_reference_intervals.tsv"))

par_stats <- top_pars %>%
  select(all_of(par_names)) %>%
  summarise(across(everything(), list(mean = mean, sd = sd,
                                      q025 = ~quantile(., 0.025),
                                      q975 = ~quantile(., 0.975)),
                   .names = "{.col}_{.fn}")) %>%
  pivot_longer(everything(), names_to = "stat", values_to = "value") %>%
  separate(stat, into = c("parameter","metric"), sep = "_(?=[^_]+$)")

save_tbl_txt(par_stats, file.path(ODE_DIR, "parameter_ensemble_statistics_v2.txt"))

# Copy core ODE source tables into a stable publication export directory.
ode_public_dir <- file.path(OUTDIR, "19_publication_exports", "ODE")
dir.create(ode_public_dir, recursive = TRUE, showWarnings = FALSE)
core_ode_files <- c(
  "ODE_model_fit_timecourse.tsv", "ODE_observed_ordinal_states.tsv",
  "ODE_parameter_set_envelope.tsv", "ODE_intervention_timecourses.tsv",
  "ODE_treatment_timing_timecourses.tsv", "ODE_local_sensitivity_detailed.tsv",
  "PRCC_global_sensitivity_v2.txt", "profile_likelihood_raw.txt",
  "parameter_identifiability.txt", "model_parameters_v2_with_reference_intervals.tsv",
  "initial_conditions_runtime.tsv", "simulation_scenarios_runtime.tsv",
  "parameter_search_bounds.tsv"
)
for (f in core_ode_files) {
  src <- file.path(ODE_DIR, f)
  if (file.exists(src)) file.copy(src, file.path(ode_public_dir, f), overwrite = TRUE)
}
message("Script 03 completed.")
