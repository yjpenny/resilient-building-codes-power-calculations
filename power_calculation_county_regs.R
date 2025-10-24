
rm(list = ls())

pacman::p_load(faux, pwr, simstudy, lfe, ggplot2, tidyverse, data.table)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))



################################################################################
#                     READ AND PROCESS DATA
################################################################################

### Read
county_data <- read_csv("county_data.csv")


### Make county_data into a balanced panel
setDT(county_data)

# Identify full set of FIPS and full year range
all_fips  <- unique(county_data$FIPS)
all_years <- seq(min(county_data$year_built), max(county_data$year_built))  

# Create complete panel
full_panel <- CJ(FIPS = all_fips, year_built = all_years)

# Merge original data onto complete panel
county_balanced <- merge(full_panel, county_data, by = c("FIPS", "year_built"), all.x = TRUE)

# Fill NAs with zeros
num_cols <- names(county_balanced)[sapply(county_balanced, is.numeric)]
county_balanced[, (num_cols) := lapply(.SD, function(x) fifelse(is.na(x), 0, x)), .SDcols = num_cols]

# Reconstruct state and state_year variable
county_balanced[, state := substr(FIPS, 1, 2)]
county_balanced[, state_year := paste0(state, year_built)]



################################################################################
#                                 SIMULATIONS
################################################################################


# Set seed in order to reproduce results
set.seed(123)

# Share of counties treated
treat_share = 0.35

# Set of treatment effects to test
treat_effects = seq(0.001, 0.01, by = 0.001)

# Number of replications
rep_count = 1000



# Function for simulated regressions
sim_power_reg <- function(treat_effect) {
  
  # Randomize treatment across counties
  def <- defData(varname = "treat_group", dist = "binary",
                 formula = treat_share)
  
  treat_vector <- genData(length(all_fips), def) %>% select(treat_group)
  treat_vector <- cbind(all_fips, treat_vector)
  names(treat_vector)[1] <- "FIPS"
  
  # Randomize treatment year if treated
  treat_vector[, treat_year := ifelse(
    treat_group == 1,
    sample(2000:2018, .N, replace = TRUE),
    9999
  )]
  
  test_data <- left_join(county_balanced, treat_vector, by = c("FIPS"))
  test_data$treat <- test_data$year_built >= test_data$treat_year
  
  # Build in the treatment effect
  test_data <- test_data %>% 
    mutate(share_built_sfha = ifelse(treat==1, share_built_sfha - treat_effect, share_built_sfha))
  
  fit <- felm(share_built_sfha ~ treat | FIPS + state_year | 0 | FIPS, test_data)
  reg_results <- summary(fit)$coefficients[1,4]
  
  return(reg_results)
}



# Execute calculation
power <- sapply(treat_effects,
                FUN = function(x) {
                  sims <- replicate(rep_count,sim_power_reg(x))
                  sim_power <- length(sims[sims<.05])/length(sims)
                  return(sim_power)})



# Combine into dataframe
plot_df <- data.frame(treat_effects, power)

# Plot the power curve
ggplot(plot_df, aes(x=treat_effects, y=power))+
  geom_point()+
  geom_line() + 
  geom_hline(yintercept = 0.8, color = "red", linetype = "dashed") +
  labs(x = "Treatment effect magnitude", y = "Power",
       title = "County-level regression",
       subtitle = "Outcome: share of SFHA housing built (mean: 0.028, sd: 0.097)") + 
  theme_bw()

ggsave("Power_figure_county_regs.png", height=4, width=6, dpi=600)





