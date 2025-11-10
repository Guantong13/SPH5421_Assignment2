# this is generated comments file
library(dplyr)      # data wrangling (mutate, join, group_by, etc.)
library(deSolve)    # deterministic ODE solver (ode)
library(ggplot2)    # plotting
library(patchwork)  # plot composition
library(scales)     # number formatting for labels

#### use the data from SINGAPORE DEPARTMENT OF STATISTICS  ####
# https://www.singstat.gov.sg/find-data/search-by-theme/population/population-and-population-structure/latest-data
# Age-structured population (18 age bands)
pop_df <- data.frame(
  "AgeGroup" = c(
    "0 - 4 Years","5 - 9 Years","10 - 14 Years","15 - 19 Years",
    "20 - 24 Years","25 - 29 Years","30 - 34 Years","35 - 39 Years",
    "40 - 44 Years","45 - 49 Years","50 - 54 Years","55 - 59 Years",
    "60 - 64 Years","65 - 69 Years","70 - 74 Years","75 - 79 Years",
    "80 - 84 Years","85 Years & Over"
  ),
  "Pop" = c(
    165550,199813,206577,211394,218686,263735,319836,320125,311772,
    302015,308978,289783,296675,272419,214617,152820,74810,47550 + 27360
  ),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Age-specific CFRs by subtype (same 18 bands)
cfr_df <-data.frame(
  "AgeGroup" = c(
    "0 - 4 Years","5 - 9 Years","10 - 14 Years","15 - 19 Years",
    "20 - 24 Years","25 - 29 Years","30 - 34 Years","35 - 39 Years",
    "40 - 44 Years","45 - 49 Years","50 - 54 Years","55 - 59 Years",
    "60 - 64 Years","65 - 69 Years","70 - 74 Years","75 - 79 Years",
    "80 - 84 Years","85 Years & Over"
  ),
  "CFR_H3N2"  = c(0.0001,0.0001,0.0001,0.0001,0.0002,0.0002,0.0002,0.0003,0.0003,
                  0.0004,0.0005,0.0006,0.0008,0.0011,0.0016,0.0024,0.0036,0.0476),
  "CFR_B"     = c(0.0001,0.0001,0.0001,0.0001,0.0002,0.0002,0.0002,0.0003,0.0003,
                  0.0004,0.0005,0.0006,0.0008,0.0011,0.0016,0.0024,0.0036,0.0408),
  "CFR_H1N1p" = c(0.0001,0.0001,0.0001,0.0001,0.0002,0.0002,0.0002,0.0003,0.0003,
                  0.0004,0.0005,0.0006,0.0008,0.0011,0.0016,0.0024,0.0036,0.0251)
)

# Merge population and CFR by age band
combined_df <- pop_df %>%
  inner_join(cfr_df, by = "AgeGroup")

#### combine some repeated rows ####
# Collapse 0–19 into one band (sum Pop, keep CFRs as-is per band for now)
combined_df$Pop[1] <- sum(combined_df$Pop[1:4])
combined_df <- combined_df[-(2:4), ]

# Collapse 20–34 into one band
combined_df$Pop[2] <- sum(combined_df$Pop[2:4])
combined_df <- combined_df[-(3:4), ]

# Collapse 35–44 into one band
combined_df$Pop[3] <- sum(combined_df$Pop[3:4])
combined_df <- combined_df[-4, ]

# and rename the combined rows
combined_df$AgeGroup[1] <- "0 - 19 Years"
combined_df$AgeGroup[2] <- "20 - 34 Years"
combined_df$AgeGroup[3] <- "35 - 44 Years"

# convert into proportions
total_pop <- sum(combined_df$Pop, na.rm = TRUE)
combined_df <- combined_df %>% mutate(Pop_prop = Pop / total_pop)

#### vacc effectiveness ####
# against death (VAC-A, VAC-B)
vacc_death_a = 0.95
vacc_death_b = 0.8

# against severe infection (reduces hospitalisation probability for vaccinated infectious)
vacc_seve_a = 0.7
vacc_seve_b = 0.65

# vacc protect (probability of blocking infection upon exposure)
vacc_proc = 0.5

# waning speed (relative; used for W class protection)
waning_rate = 0.4
vacc_waning_a = 30*9  # after 9 months
vacc_waning_b = 30*12 # after 12 months
# while these number might be incorrect

# start time of vaccine campaigns (days)
vacc_time_a = 60
vacc_time_b = 0

###### from here we want to apply the different cfr rate based on population sizes
# pro-rated categories from age 70+
combined_df_edited <- combined_df

# Merge the last 4 rows and rename the merged row
new_label <- "70 years and over"  # <-- set your preferred name

n <- nrow(combined_df_edited)
idx  <- (n-3):n        # last 4 rows indices
keep <- n-3            # row retained/overwritten by totals and weighted CFRs

# totals (sum population across 70+)
combined_df_edited$Pop[keep] <- sum(combined_df_edited$Pop[idx], na.rm = TRUE)

# population-weighted CFRs for the merged 70+ class
w <- combined_df_edited$Pop[idx]
combined_df_edited$CFR_H3N2[keep] <- weighted.mean(combined_df_edited$CFR_H3N2[idx], w, na.rm = TRUE)
combined_df_edited$CFR_B[keep]     <- weighted.mean(combined_df_edited$CFR_B[idx],     w, na.rm = TRUE)
combined_df_edited$CFR_H1N1p[keep] <- weighted.mean(combined_df_edited$CFR_H1N1p[idx], w, na.rm = TRUE)

# label + drop extra rows (remove the other three 70+ rows)
combined_df_edited$AgeGroup[keep] <- new_label
combined_df_edited <- combined_df_edited[-((n-2):n), ]

# recompute proportions for edited table (denominator = original total_pop)
combined_df_edited$Pop_prop <- combined_df_edited$Pop / total_pop

##### model structure #####
# SEIR-like vaccinated model with waning:
# S  = susceptible, V = vaccinated (full effect), W = waned vaccine (partial)
# E/VE = exposed (unvaccinated/vaccinated), I/VI = infectious, H/VH = hospital,
# R/VR = recovered, D = deaths, H_cum/VH_cum = cumulative hospital counters,
# already_vacc = cumulative doses administered (tracking coverage)
simulate_infection <- function(t, y, params, df) {
  with(as.list(c(y, params)), {
    
    S    <- y[1];  V    <- y[2];  E    <- y[3];  VE   <- y[4]
    I    <- y[5];  VI   <- y[6];  H    <- y[7];  VH   <- y[8]
    R    <- y[9];  VR   <- y[10]; 
    D    <- y[11]; W <- y[12]; 
    VH_cum <- y[13]; H_cum <- y[14]; already_vacc <- y[15]
    
    # living population size used for force of infection
    N_alive <- S + V + W + E + VE + I + VI + H + VH + R + VR 
    
    # mean daily imported infections (bounded by S)
    imported <- (5/6+50/6)/2
    imported <- if (S < imported) S else imported
    
    # daily vaccination flow (bounded by S)
    vacc_eff <- if (t > vacc_time) vacc_num else 0
    vacc_eff <- if (S < vacc_eff) S else vacc_eff
    
    # daily waning from V to W (bounded by V)
    vacc_waning_pop <- if (t > time_wane) vacc_num else 0
    vacc_waning_pop <- if(vacc_waning_pop < V) vacc_waning_pop else V
    vacc_proc_wane <- 0.4 * vacc_proc  # residual protection in W class
    
    # compute time-varying overall CFR (H3N2) with optional elder prioritisation
    if (vacc_prioritize == 1) {
      # prioritise 70+ until their population fully vaccinated
      elder_vacc <- min(already_vacc, df$Pop[9])
    } else {
      # proportional allocation to elders
      elder_vacc <- already_vacc * (df$Pop[9] / total_pop)
    }
    elder_remaining <- max(df$Pop[9] - elder_vacc, 0)
    
    # CFR weighting: non-elder bands use Pop_prop, elders use remaining headcount share
    overall_cfr <- sum(df$Pop_prop[1:8] * df$CFR_H3N2[1:8], na.rm = TRUE) +
      (elder_remaining / total_pop) * df$CFR_H3N2[9]
    
    p_d <- overall_cfr / p_h   # assume death only occur from hospitalized cases
    
    # ODE system
    dV  <- - vacc_waning_pop - beta * ((I + VI) / N_alive) * V * (1-vacc_proc) + vacc_eff 
    dS  <- - beta * ((I + VI) / N_alive) * S  - vacc_eff - imported
    dW  <- - beta * ((I + VI) / N_alive) * W * (1-vacc_proc_wane) + vacc_waning_pop
    dE  <-   beta * ((I + VI) / N_alive) * S - alpha * E 
    dVE <-  beta * ((I + VI) / N_alive) * V * (1-vacc_proc) + beta * ((I + VI) / N_alive) * W * (1-vacc_proc_wane) - alpha * VE 
    dI  <-   alpha * E - gamma * I + imported
    dVI <-  alpha * VE - gamma * VI 
    dH  <-   p_h * gamma * I - gamma * H 
    dVH <- (p_h * (1-vacc_seve)) * gamma * VI - gamma * VH 
    dR  <-  (1 - p_h) * gamma * I + (1 - p_d) * gamma * H 
    dVR <- (1 - p_h * (1-vacc_seve)) * gamma * VI  + (1 - p_d * (1-vacc_death)) * gamma * VH 
    dD  <-   p_d * gamma * H  + p_d * (1-vacc_death) * gamma * VH
    
    # cumulative counters and administered doses
    dH_cum  <- p_h * gamma * I
    dVH_cum <- p_h * (1 - vacc_seve) * gamma * VI
    dalready_vacc <- vacc_eff
    
    list(c(dS, dV, dE, dVE, dI, dVI, dH, dVH, dR, dVR, dD, dW, dVH_cum, dH_cum, dalready_vacc))
  })
}

# Initial conditions (seed I=50, everyone else susceptible)
y0 <- c(S=total_pop - 50, V=0, E=0, VE=0, I=50, VI=0, H=0, VH=0,
        R=0, VR=0,  D=0,  W = 0, VH_cum = 0, H_cum = 0, already_vacc = 0
)
times <- seq(0, 800, by=1)  # simulation horizon

# vacc A vs B, and vacc_prioritize = 0 vs 1  (4 combos)
# scenario grid (S1A/S2A use A; S1B/S2B use B; S2* prioritises elders)
scen <- tibble::tibble(
  label = c("S1A","S2A","S1B","S2B"),
  vacc_time  = c(vacc_time_a, vacc_time_a, vacc_time_b, vacc_time_b),
  time_wane  = c(vacc_waning_a, vacc_waning_a, vacc_waning_b, vacc_waning_b),
  vacc_seve  = c(vacc_seve_a, vacc_seve_a, vacc_seve_b, vacc_seve_b),
  vacc_death = c(vacc_death_a, vacc_death_a, vacc_death_b, vacc_death_b),
  vacc_prioritize = c(0,1,0,1)
)

# run baseline (iterate scenarios, solve ODE, collect summaries)
traj_list <- vector("list", nrow(scen))
summary_list <- vector("list", nrow(scen))

for (i in seq_len(nrow(scen))) {
  parms_i <- list(
    beta=0.25, alpha=1/2, gamma=1/5, p_h=0.01,
    vacc_num=round(total_pop*0.837/365),   # daily doses (target 83.7% / year)
    vacc_time=scen$vacc_time[i], vacc_prioritize=scen$vacc_prioritize[i],
    vacc_proc=vacc_proc, time_wane=scen$time_wane[i],
    vacc_death=scen$vacc_death[i], vacc_seve=scen$vacc_seve[i]
  )
  out_i <- ode(y=y0, times=times, func=simulate_infection, parms=parms_i,
               df=combined_df_edited, method="rk4") |> as.data.frame()
  out_i$label <- scen$label[i]
  
  # store trajectories for plotting
  traj_list[[i]] <- out_i |>
    transmute(time,
              IplusVI   = I + VI,
              DeathsCum = D,
              HospCum   = H_cum + VH_cum,
              label)
  
  # store final totals for reporting
  last <- nrow(out_i)
  summary_list[[i]] <- tibble::tibble(
    label = scen$label[i],
    total_infection = out_i[last,"R"] + out_i[last,"VR"] + out_i[last,"D"],
    total_hospital  = out_i[last,"H_cum"] + out_i[last,"VH_cum"],
    total_death     = out_i[last,"D"],
    total_dose      = out_i[last,"already_vacc"]
  )
}

df_lines <- dplyr::bind_rows(traj_list)
results  <- dplyr::bind_rows(summary_list)
print(results)

# obtain max number of ICU per day (proxy: H + VH at time t)
parms_4 <- list(
  beta=0.25, alpha=1/2, gamma=1/5, p_h=0.01,
  vacc_num=round(total_pop*0.837/365),
  vacc_time=scen$vacc_time[4], vacc_prioritize=scen$vacc_prioritize[4],
  vacc_proc=vacc_proc, time_wane=scen$time_wane[4],
  vacc_death=scen$vacc_death[4], vacc_seve=scen$vacc_seve[4]
)

out <- ode(y=y0, times=times, func=simulate_infection, parms=parms_4,
           df=combined_df_edited, method="rk4") |> as.data.frame()

h <- out$H+out$VH
max(h)              # peak concurrent hospital occupancy
which(h == max(h))  # day of peak

# plotting settings
df_lines$label <- factor(df_lines$label, levels = c("S1A","S2A","S1B","S2B"))
palette_common <- c("S1A"="black","S2A"="steelblue","S1B"="firebrick","S2B"="forestgreen")
palette_ab <- c(A = "darkblue", B = "coral4")
base_sz <- 13

# infections: average by program A/B across S1/S2
df_inf_combined <- df_lines %>%
  mutate(program = ifelse(endsWith(as.character(label), "A"), "A", "B")) %>%
  group_by(time, program) %>%
  summarise(IplusVI = mean(IplusVI, na.rm = TRUE), .groups = "drop")

inf_baseline <- ggplot(df_inf_combined, aes(time, IplusVI, color = program)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = palette_ab) +
  labs(x = "Day", y = "Infections", color = "") +
  theme_classic(base_size = base_sz) +
  theme(legend.position = "bottom")

# hospitalisations: average by program
df_hosp_combined <- df_lines %>%
  mutate(program = ifelse(endsWith(as.character(label), "A"), "A", "B")) %>%
  group_by(time, program) %>%
  summarise(HospCum = mean(HospCum, na.rm = TRUE), .groups = "drop")

hosp_baseline <- ggplot(df_hosp_combined, aes(time, HospCum, color = program)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = palette_ab) +
  labs(x = "Day", y = "Cumulative hospitalisations", color = "") +
  theme_classic(base_size = base_sz) +
  theme(legend.position = "bottom")

# deaths: show all four scenarios
death_baseline <- ggplot(df_lines, aes(time, DeathsCum, color = label)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = palette_common) +
  labs(x = "Day", y = "Cumulative deaths", color = NULL) +
  theme_classic(base_size = base_sz) +
  theme(legend.position = "bottom")

inf_baseline | hosp_baseline | death_baseline

#########################################################
### another intervention if we use B followed by A ######
##########################################################
# simulate_infection_BA: start with vaccine B, switch to A at ct=60.
# Also enforces a coverage cap (coverage in [0,1]) for total administered doses.
simulate_infection_BA <- function(t, y, params, df, coverage) {
  with(as.list(c(y, params)), {
    
    S    <- y[1];  V    <- y[2];  E    <- y[3];  VE   <- y[4]
    I    <- y[5];  VI   <- y[6];  H    <- y[7];  VH   <- y[8]
    R    <- y[9];  VR   <- y[10]; D    <- y[11]; W <- y[12]
    VH_cum <- y[13]; H_cum <- y[14]; already_vacc <- y[15]
    
    N_alive <- S + V + W + E + VE + I + VI + H + VH + R + VR
    
    imported <- (5/6+50/6)/2
    imported <- if (S < imported) S else imported
    
    # --- time-varying efficacies (switch at t >= change_time) ---
    # Provide these in `parms`: change_time, vacc_seve_after, vacc_death_after, vacc_proc_after
    ct <- 60
    seve_t  <- if (t >= ct)  vacc_seve_after  else vacc_seve
    death_t <- if (t >= ct)  vacc_death_after else vacc_death
    
    vacc_proc_wane <- 0.4 * vacc_proc
    # ------------------------------------------------------------
    
    # baseline vaccination flow (bounded by supply and S)
    vacc_eff <- if (t > vacc_time) vacc_num else 0
    vacc_eff <- if (S < vacc_eff) S else vacc_eff
    # enforce population-level coverage cap
    vacc_eff <- if (already_vacc < N_alive*coverage) min(vacc_eff, N_alive*coverage - already_vacc ) else 0
    
    # waning: allow both strains’ schedules (compound rule as given)
    vacc_waning_pop <- if (t < time_wane_after + ct ) 0 else vacc_num
    vacc_waning_pop <- if ( (t > time_wane) || (t <= (time_wane + ct))) 2*vacc_waning_pop else vacc_waning_pop
    vacc_waning_pop <- if (vacc_waning_pop < V) vacc_waning_pop else V
    
    # elder prioritisation for CFR weighting (same logic as baseline)
    if (vacc_prioritize == 1) {
      elder_vacc <- min(already_vacc, df$Pop[9])
    } else {
      elder_vacc <- already_vacc * (df$Pop[9] / total_pop)
    }
    elder_remaining <- max(df$Pop[9] - elder_vacc, 0)
    
    overall_cfr <- sum(df$Pop_prop[1:8] * df$CFR_H3N2[1:8], na.rm = TRUE) +
      (elder_remaining / total_pop) * df$CFR_H3N2[9]
    p_d <- overall_cfr / p_h
    
    # ODEs under time-varying vaccine effects
    dV  <- - vacc_waning_pop - beta * ((I + VI) / N_alive) * V * (1 - vacc_proc) + vacc_eff
    dS  <- - beta * ((I + VI) / N_alive) * S - vacc_eff - imported
    dW  <- - beta * ((I + VI) / N_alive) * W * (1 - vacc_proc_wane) + vacc_waning_pop
    dE  <-   beta * ((I + VI) / N_alive) * S - alpha * E
    dVE <-   beta * ((I + VI) / N_alive) * V * (1 - vacc_proc) +
      beta * ((I + VI) / N_alive) * W * (1 - vacc_proc_wane) - alpha * VE
    dI  <-   alpha * E - gamma * I + imported
    dVI <-   alpha * VE - gamma * VI
    dH  <-   p_h * gamma * I - gamma * H
    dVH <-   (p_h * (1 - seve_t)) * gamma * VI - gamma * VH
    dR  <-   (1 - p_h) * gamma * I + (1 - p_d) * gamma * H
    dVR <-   (1 - p_h * (1 - seve_t)) * gamma * VI + (1 - p_d * (1 - death_t)) * gamma * VH
    dD  <-    p_d * gamma * H + p_d * (1 - death_t) * gamma * VH
    
    dH_cum  <- p_h * gamma * I
    dVH_cum <- p_h * (1 - seve_t) * gamma * VI
    dalready_vacc <- vacc_eff
    
    list(c(dS, dV, dE, dVE, dI, dVI, dH, dVH, dR, dVR, dD, dW, dVH_cum, dH_cum, dalready_vacc))
  })
}

# switch vacc_prioritize = 0 and 1 for the BA1 and BA2 result  
parms_BA <- list(
  beta=0.25, alpha=1/2, gamma=1/5, p_h=0.01,
  vacc_num=round(total_pop*0.837/365),
  vacc_time=vacc_time_a, vacc_prioritize=1,
  vacc_proc=0.5, time_wane=vacc_waning_b, vacc_death=vacc_death_b, vacc_seve=vacc_seve_b,
  change_time = 60,
  vacc_seve_after  = vacc_seve_a,
  vacc_death_after = vacc_death_a,
  time_wane_after  = vacc_waning_a
)

# Run BA switching strategy (coverage = 100%)
out_ab <- ode(y=y0, times=times, func=simulate_infection_BA, parms=parms_BA,
              df=combined_df_edited, coverage = 1, method="rk4") |> as.data.frame()

# Prepare comparison with S1A/S1B
df_ba <- out_ab |>
  dplyr::transmute(time,
                   IplusVI   = I + VI,
                   HospCum   = H_cum + VH_cum,
                   DeathsCum = D,
                   label = "BA1")

# compare with S1A and S1B
df_base_S1 <- df_lines |>
  dplyr::filter(label %in% c("S1A","S1B")) |>
  dplyr::select(time, IplusVI, HospCum, DeathsCum, label)

df_cmp <- dplyr::bind_rows(df_base_S1, df_ba)
df_cmp$label <- factor(df_cmp$label, levels = c("S1A","S1B","BA1"))

# keep these fixed (colours/linetypes/widths)
palette_cmp <- c(
  "S1A" = "black",
  "S1B" = "firebrick",
  "BA1"  = "dodgerblue2"   # high-contrast
)
lt_cmp <- c("S1A"="solid", "S1B"="solid", "BA1"="longdash")
lw_cmp <- c("S1A"=0.9, "S1B"=0.9, "BA1"=0.9)

# three-panel comparison plots (Infections / Hosp / Deaths)
p_inf <- ggplot(df_cmp, aes(time, IplusVI, color=label, linetype=label, linewidth=label)) +
  geom_line() +
  scale_color_manual(values=palette_cmp) +
  scale_linetype_manual(values=lt_cmp) +
  scale_linewidth_manual(values=lw_cmp, guide="none") +
  labs(x="Day", y="Infections", color=NULL, linetype=NULL) +
  theme_classic(base_size=13) + theme(legend.position="bottom")

p_hosp <- ggplot(df_cmp, aes(time, HospCum, color=label, linetype=label, linewidth=label)) +
  geom_line() +
  scale_color_manual(values=palette_cmp) +
  scale_linetype_manual(values=lt_cmp) +
  scale_linewidth_manual(values=lw_cmp, guide="none") +
  labs(x="Day", y="Cumulative hospitalisations", color=NULL, linetype=NULL) +
  theme_classic(base_size=13) + theme(legend.position="bottom")

p_death <- ggplot(df_cmp, aes(time, DeathsCum, color=label, linetype=label, linewidth=label)) +
  geom_line() +
  scale_color_manual(values=palette_cmp) +
  scale_linetype_manual(values=lt_cmp) +
  scale_linewidth_manual(values=lw_cmp, guide="none") +
  labs(x="Day", y="Cumulative deaths", color=NULL, linetype=NULL) +
  theme_classic(base_size=13) + theme(legend.position="bottom")

# plot to compare with
(p_inf | p_hosp | p_death) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# to report the numbers (S1A vs BA1 deltas)
s1a_inf  <- results$total_infection[results$label == "S1A"]
s1a_hosp <- results$total_hospital [results$label == "S1A"]
s1a_death<- results$total_death    [results$label == "S1A"]

last_ba <- nrow(out_ab)
ba_inf   <- out_ab[last_ba, "R"] + out_ab[last_ba, "VR"] + out_ab[last_ba, "D"]
ba_hosp  <- out_ab[last_ba, "H_cum"] + out_ab[last_ba, "VH_cum"]
ba_death <- out_ab[last_ba, "D"]

# get the differences (positive means S1A - BA1)
diff_inf   <- s1a_inf - ba_inf
diff_hosp  <- s1a_hosp - ba_hosp
diff_death <- s1a_death - ba_death

# then compare coverage (80% cap)
out_ab_0.8 <- ode(y=y0, times=times, func=simulate_infection_BA, parms=parms_BA,
                  df=combined_df_edited, coverage = 0.8, method="rk4") |> as.data.frame()

# generate comparison df (BA1 vs BA3 where BA3=80% coverage)
df_ba1 <- out_ab |>
  dplyr::transmute(time,
                   IplusVI   = I + VI,
                   HospCum   = H_cum + VH_cum,
                   DeathsCum = D,
                   label = "BA1")

df_ba08 <- out_ab_0.8 |>
  dplyr::transmute(time,
                   IplusVI   = I + VI,
                   HospCum   = H_cum + VH_cum,
                   DeathsCum = D,
                   label = "BA3")

df_cmp_ba <- dplyr::bind_rows(df_ba1, df_ba08)
df_cmp_ba$label <- factor(df_cmp_ba$label, levels = c("BA1","BA3"))

# plotting settings for BA coverage comparison
palette_ba <- c("BA1"="#1f78b4", "BA3"="#ff7f00")
lt_ba      <- c("BA1"="solid",  "BA3"="longdash")
lw_ba      <- c("BA1"=1.0,      "BA3"=1.0)

# plots infections, hospitalisations & deaths
p_inf_ba <- ggplot(df_cmp_ba, aes(time, IplusVI, color=label, linetype=label, linewidth=label)) +
  geom_line() +
  scale_color_manual(values=palette_ba) +
  scale_linetype_manual(values=lt_ba) +
  scale_linewidth_manual(values=lw_ba, guide="none") +
  labs(x="Day", y="Infections", color=NULL, linetype=NULL) +
  theme_classic(base_size=13) + theme(legend.position="bottom")

p_hosp_ba <- ggplot(df_cmp_ba, aes(time, HospCum, color=label, linetype=label, linewidth=label)) +
  geom_line() +
  scale_color_manual(values=palette_ba) +
  scale_linetype_manual(values=lt_ba) +
  scale_linewidth_manual(values=lw_ba, guide="none") +
  labs(x="Day", y="Cumulative hospitalisations", color=NULL, linetype=NULL) +
  theme_classic(base_size=13) + theme(legend.position="bottom")

p_death_ba <- ggplot(df_cmp_ba, aes(time, DeathsCum, color=label, linetype=label, linewidth=label)) +
  geom_line() +
  scale_color_manual(values=palette_ba) +
  scale_linetype_manual(values=lt_ba) +
  scale_linewidth_manual(values=lw_ba, guide="none") +
  labs(x="Day", y="Cumulative deaths", color=NULL, linetype=NULL) +
  theme_classic(base_size=13) + theme(legend.position="bottom")

(p_inf_ba | p_hosp_ba | p_death_ba) + patchwork::plot_layout(guides="collect") &
  theme(legend.position="bottom")

# generate numbers (BA1 vs BA3)
last_ba1  <- nrow(out_ab)
ba1_inf   <- out_ab[last_ba1,  "R"] + out_ab[last_ba1,  "VR"] + out_ab[last_ba1,  "D"]
ba1_hosp  <- out_ab[last_ba1,  "H_cum"] + out_ab[last_ba1,  "VH_cum"]
ba1_death <- out_ab[last_ba1,  "D"]

last_ba08  <- nrow(out_ab_0.8)
ba08_inf   <- out_ab_0.8[last_ba08, "R"] + out_ab_0.8[last_ba08, "VR"] + out_ab_0.8[last_ba08, "D"]
ba08_hosp  <- out_ab_0.8[last_ba08, "H_cum"] + out_ab_0.8[last_ba08, "VH_cum"]
ba08_death <- out_ab_0.8[last_ba08, "D"]

# report the differences
ba08_inf  - ba1_inf
ba08_hosp - ba1_hosp
ba08_death - ba1_death

# percentages (BA3 relative change vs BA1)
100*(ba08_inf/ba1_inf - 1)
100*(ba08_hosp/ba1_hosp - 1)
100*(ba08_death/ba1_death - 1)

#################################
####### sensitivity analysis #######
###############################
# Build baseline (S1A/S1B), then LOW/HIGH variants for vacc_proc, vacc_seve, vacc_death.

# S1A, S1B for sensitivity baseline
scen <- tibble::tibble(
  label = c("S1A","S1B"),
  vacc_time  = c(vacc_time_a,  vacc_time_b),
  time_wane  = c(vacc_waning_a, vacc_waning_b),
  vacc_seve  = c(vacc_seve_a,  vacc_seve_b),
  vacc_death = c(vacc_death_a, vacc_death_b),
  vacc_proc  = c(vacc_proc,    vacc_proc),
  vacc_prioritize = c(0, 1)
)

traj_list    <- vector("list", nrow(scen))
summary_list <- vector("list", nrow(scen))

for (i in seq_len(nrow(scen))) {
  parms_i <- list(
    beta=0.25, alpha=1/2, gamma=1/5, p_h=0.01,
    vacc_num=round(total_pop*0.837/365),
    vacc_time=scen$vacc_time[i], vacc_prioritize=scen$vacc_prioritize[i],
    vacc_proc=scen$vacc_proc[i], time_wane=scen$time_wane[i],
    vacc_death=scen$vacc_death[i], vacc_seve=scen$vacc_seve[i]
  )
  out_i <- ode(y=y0, times=times, func=simulate_infection, parms=parms_i,
               df=combined_df_edited, method="rk4") |> as.data.frame()
  out_i$label   <- scen$label[i]
  out_i$variant <- "baseline"
  
  traj_list[[i]] <- out_i |>
    transmute(time,
              IplusVI   = I + VI,
              CumInf    = R + VR + D,
              DeathsCum = D,
              HospCum   = H_cum + VH_cum,
              label, variant)
  last <- nrow(out_i)
  summary_list[[i]] <- tibble::tibble(
    label = scen$label[i], variant = "baseline",
    total_infection = out_i[last,"R"] + out_i[last,"VR"] + out_i[last,"D"],
    total_hospital  = out_i[last,"H_cum"] + out_i[last,"VH_cum"],
    total_death     = out_i[last,"D"],
    total_dose      = out_i[last,"already_vacc"]
  )
}

df_lines <- bind_rows(traj_list)
results  <- bind_rows(summary_list)

# low / high tables (joint changes of vacc_proc, vacc_seve, vacc_death), with arbitrary numbers
scen_low <- tibble::tibble(
  label = c("S1A","S1B"),
  vacc_time  = c(vacc_time_a,  vacc_time_b),
  time_wane  = c(vacc_waning_a, vacc_waning_b),
  vacc_seve  = c(0.50, 0.45),
  vacc_death = c(0.80, 0.50),
  vacc_proc  = c(0.40, 0.40),
  vacc_prioritize = c(0, 1)
)

scen_high <- tibble::tibble(
  label = c("S1A","S1B"),
  vacc_time  = c(vacc_time_a,  vacc_time_b),
  time_wane  = c(vacc_waning_a, vacc_waning_b),
  vacc_seve  = c(0.90, 0.85),
  vacc_death = c(0.99, 0.90),
  vacc_proc  = c(0.60, 0.60),
  vacc_prioritize = c(0, 1)
)

# low variants
low_traj_list <- vector("list", nrow(scen_low))
low_sum_list  <- vector("list", nrow(scen_low))

for (i in seq_len(nrow(scen_low))) {
  parms_i <- list(
    beta=0.25, alpha=1/2, gamma=1/5, p_h=0.01,
    vacc_num=round(total_pop*0.837/365),
    vacc_time=scen_low$vacc_time[i], vacc_prioritize=scen_low$vacc_prioritize[i],
    vacc_proc=scen_low$vacc_proc[i], time_wane=scen_low$time_wane[i],
    vacc_death=scen_low$vacc_death[i], vacc_seve=scen_low$vacc_seve[i]
  )
  out_i <- ode(y=y0, times=times, func=simulate_infection, parms=parms_i,
               df=combined_df_edited, method="rk4") |> as.data.frame()
  out_i$label   <- scen_low$label[i]
  out_i$variant <- "low"
  low_traj_list[[i]] <- out_i |>
    transmute(time,
              IplusVI   = I + VI,
              CumInf    = R + VR + D, 
              DeathsCum = D,
              HospCum   = H_cum + VH_cum,
              label, variant)
  last <- nrow(out_i)
  low_sum_list[[i]] <- tibble::tibble(
    label = scen_low$label[i], variant = "low",
    total_infection = out_i[last,"R"] + out_i[last,"VR"] + out_i[last,"D"],
    total_hospital  = out_i[last,"H_cum"] + out_i[last,"VH_cum"],
    total_death     = out_i[last,"D"],
    total_dose      = out_i[last,"already_vacc"]
  )
}
df_low  <- bind_rows(low_traj_list)
res_low <- bind_rows(low_sum_list)

# and high variants
high_traj_list <- vector("list", nrow(scen_high))
high_sum_list  <- vector("list", nrow(scen_high))

for (i in seq_len(nrow(scen_high))) {
  parms_i <- list(
    beta=0.25, alpha=1/2, gamma=1/5, p_h=0.01,
    vacc_num=round(total_pop*0.837/365),
    vacc_time=scen_high$vacc_time[i], vacc_prioritize=scen_high$vacc_prioritize[i],
    vacc_proc=scen_high$vacc_proc[i], time_wane=scen_high$time_wane[i],
    vacc_death=scen_high$vacc_death[i], vacc_seve=scen_high$vacc_seve[i]
  )
  out_i <- ode(y=y0, times=times, func=simulate_infection, parms=parms_i,
               df=combined_df_edited, method="rk4") |> as.data.frame()
  out_i$label   <- scen_high$label[i]
  out_i$variant <- "high"
  high_traj_list[[i]] <- out_i |>
    transmute(time,
              IplusVI   = I + VI,
              CumInf    = R + VR + D,
              DeathsCum = D,
              HospCum   = H_cum + VH_cum,
              label, variant)
  last <- nrow(out_i)
  high_sum_list[[i]] <- tibble::tibble(
    label = scen_high$label[i], variant = "high",
    total_infection = out_i[last,"R"] + out_i[last,"VR"] + out_i[last,"D"],
    total_hospital  = out_i[last,"H_cum"] + out_i[last,"VH_cum"],
    total_death     = out_i[last,"D"],
    total_dose      = out_i[last,"already_vacc"]
  )
}
df_high  <- bind_rows(high_traj_list)
res_high <- bind_rows(high_sum_list)

# combine all trajectories and results
df_lines <- bind_rows(df_lines, df_low, df_high)
results  <- bind_rows(results,  res_low, res_high)
print(results)

# plots: baseline/low/high overlaid, facetted by vaccine A/B and scenario type
df_lines$label   <- factor(df_lines$label, levels = c("S1A","S1B"))
df_lines$variant <- factor(df_lines$variant, levels = c("baseline","low","high"))

palette_common <- c("S1A"="black","S1B"="firebrick")
palette_ab     <- c(A = "darkblue", B = "coral4")
lt_map         <- c("baseline"="solid","low"="dashed","high"="twodash")
base_sz <- 13

# infections (cumulative) averaged by A/B within variant
df_inf_combined <- df_lines |>
  mutate(program = ifelse(endsWith(as.character(label), "A"), "A", "B")) |>
  group_by(time, program, variant) |>
  summarise(CumInf = mean(CumInf, na.rm = TRUE), .groups = "drop")

p_inf <- ggplot(df_inf_combined,
                aes(time, CumInf, color = program, linetype = variant)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = palette_ab, name = "Vaccine") +
  scale_linetype_manual(values = lt_map, name = "scenario") +
  labs(x = "Day", y = "Cumulative infections") +
  theme_classic(base_size = base_sz) +
  theme(legend.position = "bottom")

# hospitalisations
df_hosp_combined <- df_lines |>
  mutate(program = ifelse(endsWith(as.character(label), "A"), "A", "B")) |>
  group_by(time, program, variant) |>
  summarise(HospCum = mean(HospCum, na.rm = TRUE), .groups = "drop")

p_hosp <- ggplot(df_hosp_combined,
                 aes(time, HospCum, color = program, linetype = variant)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = palette_ab, name = "Vaccine") +
  scale_linetype_manual(values = lt_map, name = "scenario") +
  labs(x = "Day", y = "Cumulative hospitalisations") +
  theme_classic(base_size = base_sz) +
  theme(legend.position = "bottom")

# and deaths (show S1A vs S1B; linetype encodes baseline/low/high)
p_death <- ggplot(filter(df_lines, label %in% c("S1A","S1B")),
                  aes(time, DeathsCum, color = label, linetype = variant)) +
  geom_line(linewidth = 1, show.legend = c(colour = TRUE, linetype = FALSE)) +
  scale_color_manual(values = palette_common, name = NULL) +
  scale_linetype_manual(values = lt_map, guide = "none") +
  labs(x = "Day", y = "Cumulative deaths") +
  theme_classic(base_size = base_sz) +
  theme(legend.position = "bottom")

# plot together
(p_inf | p_hosp | p_death) + patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# tornado plots
# change to function here

# Tornado-style log-scaled bars comparing LOW/HIGH vs BASELINE for each metric.
# offset avoids log(0); shrink pulls bars inward so labels can sit outside.
plot_tornado_log_raw <- function(results, offset = 1, shrink = 0.95, base_size = 13){
  # use offset to have base length
  metric_lvls <- c("Infections","Hospitalisations","Deaths")
  
  res_wide <- results %>%
    select(label, variant, total_infection, total_hospital, total_death) %>%
    pivot_longer(-c(label, variant), names_to="metric", values_to="value") %>%
    pivot_wider(names_from=variant, values_from=value)
  
  d_long <- res_wide %>%
    mutate(delta_low  = low  - baseline,
           delta_high = high - baseline) %>%
    select(label, metric, delta_low, delta_high) %>%
    pivot_longer(starts_with("delta_"), names_to="side", values_to="delta") %>%
    mutate(side   = factor(side, levels=c("delta_low","delta_high"),
                           labels=c("LOW vs BASE","HIGH vs BASE")),
           metric = factor(metric,
                           levels=c("total_infection","total_hospital","total_death"),
                           labels=metric_lvls))
  
  # using log10 of absolute change with sign
  plot_dat <- d_long %>%
    mutate(
      x_raw = sign(delta) * log10(abs(delta) + offset),
      delta_disp = shrink * x_raw,
      lbl = number(delta, big.mark = ",",
                   accuracy = ifelse(max(abs(delta), na.rm = TRUE) >= 1e4, 1, 0.1))
    )
  
  xmax <- ceiling(max(abs(plot_dat$x_raw), na.rm = TRUE))
  xpad <- 0.08 * xmax
  
  cols_side <- c("LOW vs BASE"="#C0392B", "HIGH vs BASE"="#1E8449")
  
  ggplot(plot_dat, aes(x = delta_disp, y = metric, fill = side)) +
    geom_col(width = 0.34, alpha = 0.95) +
    geom_text(aes(label = lbl,
                  x = delta_disp + xpad * sign(delta_disp)),
              size = 4.6, fontface = "bold", color = "black", vjust = 0.5) +
    scale_fill_manual(values = cols_side) +
    scale_x_continuous(
      limits = c(-xmax - xpad, xmax + xpad),
      breaks = seq(-xmax, xmax, by = 1),
      labels = function(b) number(b, accuracy = 1)
    ) +
    labs(
      x = paste0("Change vs baseline (signed log10; offset=", offset, ")"),
      y = NULL, fill = NULL,
      title = "One-way sensitivity: LOW / HIGH vs BASELINE"
    ) +
    theme_classic(base_size = base_size) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "white", colour = "black"),
          strip.text = element_text(face = "bold")) +
    facet_grid(. ~ label)
}

plot_tornado_log_raw(results)
