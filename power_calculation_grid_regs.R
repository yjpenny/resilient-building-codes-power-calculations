
rm(list = ls())

pacman::p_load(faux, pwr, simstudy, lfe, ggplot2, tidyverse, data.table)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))



################################################################################
#                     READ AND PROCESS DATA
################################################################################

### Read
gridded_data <- read_csv("gridded_data.csv")

### Make county_data into a balanced panel
setDT(gridded_data)

# Generate a "clean" cell ID
gridded_data[, cell_id := .GRP, by = cell]
gridded_data$cell <- NULL

# Identify full set of FIPS and full year range
all_cells  <- unique(gridded_data$cell_id)
all_years <- seq(min(gridded_data$year_built), max(gridded_data$year_built))  

# Create complete panel
full_panel <- CJ(cell_id = all_cells, year_built = all_years)

# Merge original data onto complete panel
gridded_balanced <- merge(full_panel, gridded_data, by = c("cell_id", "year_built"), all.x = TRUE)

# Fill NAs with zeros
num_cols <- names(gridded_balanced)[sapply(gridded_balanced, is.numeric)]
gridded_balanced[, (num_cols) := lapply(.SD, function(x) fifelse(is.na(x), 0, x)), .SDcols = num_cols]

# Reconstruct CID and CID_year variable
gridded_balanced$CID <- NULL
gridded_balanced$CID_year <- NULL

cell_level <- unique(gridded_data[, .(cell_id, CID)])
gridded_balanced <- merge(gridded_balanced, cell_level, by = "cell_id", all.x = TRUE)
gridded_balanced[, CID_year := paste0(CID, year_built)]



################################################################################
#                                 SIMULATIONS
################################################################################


# Set seed in order to reproduce results
set.seed(123)

# Share of CIDs treated
treat_share = 0.35

# Set of treatment effects to test
treat_effects = seq(0.005, 0.015, by = 0.002)


# Number of replications
rep_count = 500
  
  
# List of communities
CID_list <- unique(gridded_balanced$CID)


# Function for simulated regressions
sim_power_reg <- function(treat_effect) {
  
  # Randomize treatment across counties
  def <- defData(varname = "treat_group", dist = "binary",
                 formula = treat_share)
  
  treat_vector <- genData(length(CID_list), def) %>% select(treat_group)
  treat_vector <- cbind(CID_list, treat_vector)
  names(treat_vector)[1] <- "CID"
  
  # Randomize treatment year if treated
  treat_vector[, treat_year := ifelse(
    treat_group == 1,
    sample(2000:2018, .N, replace = TRUE),
    9999
  )]
  
  test_data <- left_join(gridded_balanced, treat_vector, by = c("CID"))
  test_data$treat <- test_data$year_built >= test_data$treat_year
  
  # Build in the treatment effect
  test_data <- test_data %>% 
    mutate(ln_built = ifelse(treat==1 & SFHA==1, ln_built + treat_effect, ln_built))
  
  fit <- felm(ln_built ~ treat*SFHA | cell_id + CID_year | 0 | CID, test_data)
  reg_results <- summary(fit)$coefficients[3,4]
  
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
       title = "Grid cell level regression",
       subtitle = "Outcome: log housing built") + 
  theme_bw()

ggsave("Power_figure_grid_regs.png", height=4, width=6, dpi=600)





