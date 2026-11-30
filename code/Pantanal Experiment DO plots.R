#DETBAM Pantanal- Dilution Experiment
#DO Calculations and plots
#Marcarelli 12 Nov 2026

#packages used in this code - only install if needed
#install.packages("tidyverse")

#libraries used in this code
library(tidyverse)

#read in winkler data from experiments
data_o2 <- read_csv("data/Pantanal_Experiment_Winkler.csv")

#look at data to make sure it looks cool
head(data_o2)
tail(data_o2)

#set thiosulfate concentration
thiosulfate_N <- 0.00891

#calculate concentrations, streamline for combining with intro
data_o2 <- data_o2 %>%
  #make dilution treatment categorical
  mutate(Dilution = as.factor(Dilution))%>%
  #calculate oxygen concentrations
  mutate(oxygen_mgL = thiosulfate_mL*thiosulfate_N*8000/Volume_mL)%>%
  # Calculate the average
  mutate(method = "titration")%>%
  select(Time_h, Dilution, Location, oxygen_mgL, method)

#read in Initial data from experiments
data_o2_initial <- read_csv("data/Pantanal_Experiment_InitialDO.csv")

#show me colnames to make reorganization easier
colnames(data_o2_initial)

#reorganize data to merge with winkler dataframe
data_o2_initial <- data_o2_initial %>%
  #set time as zero
  mutate(Time_h = 0)%>%
  #make dilution treatment categorical
  mutate(Dilution = as.factor(Dilution))%>%
  select(Time_h, Dilution, Location, "SONDE-DO_mgL", 
         "DO_saturation_calculated", "MEIO-Corrected")%>%
  rename(sonde = "SONDE-DO_mgL", 
         saturation = "DO_saturation_calculated",
         ratio_correct = "MEIO-Corrected") %>%
  pivot_longer(cols = sonde:ratio_correct, 
         names_to = "method", values_to = "oxygen_mgL")%>%
  filter(method != "sonde")

data_o2_summary <- bind_rows(data_o2_initial, data_o2)

#now summarize data for plotting
data_o2_summary <- data_o2_summary %>%
  group_by(Time_h, Dilution, Location) %>%
  summarise(oxygen_mL = mean(oxygen_mgL, na.rm = TRUE), 
            oxygen_SD = sd(oxygen_mgL, na.rm = TRUE),
            .groups = "drop")

data_o2_plot <- ggplot(data_o2_summary, aes(x = Time_h, 
                                    y = oxygen_mL, group = Dilution)) +
  geom_errorbar(aes(ymin = oxygen_mL - oxygen_SD, 
                    ymax = oxygen_mL + oxygen_SD), 
                width = 6, linewidth = 0.2) +
  geom_point(size = 2.5, aes(color = Dilution)) +
  geom_line(linetype = "dotted", aes(color = Dilution))+
  facet_wrap(~ Location, nrow = 1) +
  theme_bw()

#view the plot
data_o2_plot  
