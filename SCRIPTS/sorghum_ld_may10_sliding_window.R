csv_dir <- "~/Downloads/"
pattern <- "_overlapping.txt"

files <- list.files(csv_dir,pattern,full.names = TRUE)
files
files <- files[2:11]

library(furrr)
library(tidyverse)
library(data.table)
library(collapse)
library(scales)
library(ggplot2)

dat1 <- map_df(files,fread)


colnames(dat1) <- c("file","threshold","distance")


dat1 <- na.omit(dat1)

dat1 <- dat1 %>%
  fmutate(
    chromosome = str_extract(file, "Chr\\d+"),
    number = as.numeric(str_extract(file, "(?<=_)\\d{4}(?=\\.bin\\.gz$)"))
  ) 


# Assuming your data is stored in a data frame called 'dat1'

# Step size and window size
step_size <- 200000
window_size <- 1000000

# Calculate the positions for each window
dat1$position <- (dat1$number - 1) * step_size + window_size/2
dat1 <- dat1 %>%
  fmutate(distance.mb=distance/1e6,
          position.mb=position/1e6)

threshold1 <- dat1 %>% filter(threshold==0.1)

write.csv(threshold1,"sorgh_permb_lookup_sliding.csv",row.names = FALSE)

heatmap_plot2 <- ggplot(threshold1, aes(x = position.mb, y = 0.2, fill = distance.mb)) +
  geom_tile(height = 0.1) +
  scale_fill_gradient(low = "#0072B2", high = "#D55E00",
                      na.value = "white",  # Specify the color for missing values
                      labels = comma,
                      guide = guide_colorbar(title.position = "top",
                                             title.hjust = 0.5,
                                             barheight = 0.5,
                                             barwidth = 5)) +
  labs(x = "Megabases (Mb)", y = "", fill = "Distance",
       title = "",
       subtitle = "",
       tag="b") +
  facet_wrap(~chromosome, ncol = 5, scales = "free_x") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 12, hjust = 0.5),
        legend.position = "bottom",
        legend.key.width = unit(1, "cm"),
        legend.key.height = unit(0.3, "cm"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 8),
        strip.text = element_text(face = "bold", size = 12))

heatmap_plot2

plot_grid(heatmap_plot1,heatmap_plot2,heatmap_plot3,ncol = 1)

ggsave("~/Desktop/SUPPLEMENTARY/set_sorgh_sliding_ld_decay_aug7.pdf",dpi=600,width = 20,height = 10,units = "in")
