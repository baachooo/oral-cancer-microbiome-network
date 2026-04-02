# 4. Taxa abundance analysis

## 4.1 Relative abundance

ps.ra <- transform_sample_counts(ps.3, function(x){ x/sum(x) })
ps.ra %>% psmelt -> ps.melt.w.tax

## 4.2 Actinomycetota

compare.set = list(c("N", "P"))

ps.melt.w.tax %>% 
  filter(Phylum %in% c("Actinomycetota")) %>% 
  group_by(group, group_2, group_3, Sample) %>% 
  summarise(sum = sum(Abundance)) %>% 
  mutate(group_2 = factor(group_2, c("DYS" ,"CC"))) %>%
  ggplot(aes(x = group_3, y = sum, fill = group_3)) +
  geom_boxplot(outlier.size = 1) +
  stat_compare_means(comparisons = compare.set, size = 3, vjust = -0.1) +
  facet_nested(. ~ group_2) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = NULL, y = "Abundance") +
  theme(strip.background = element_blank(),
        strip.text.x =element_text(size = 11, face = 2),
        legend.position = "none") -> p

ggsave("fig/Figure_3A.jpg", p, width = 2.5, height = 2, dpi = 300)