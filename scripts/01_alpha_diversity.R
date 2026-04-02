# 2. Alpha diversity analysis

alpha.div <- estimate_richness(ps.3, split = T, measures=c("Observed", "InvSimpson", "Shannon", "Chao1")) %>% 
  dplyr::select(-starts_with("se."))

alpha.div %>% 
  rownames_to_column("sample_id") %>% 
  left_join(meta.info) %>% 
  pivot_longer(cols = Observed:InvSimpson, names_to = "method", values_to = "value") %>% 
  mutate(method = factor(method, c("Observed", "InvSimpson", "Shannon", "Chao1"))) -> alpha.div.long


alpha.div.long %>% 
  ggplot(aes(x = group, y = value, color = group)) + 
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(shape = 21, color = "black", alpha = 0.3, height = 0, size = 1) +
  facet_wrap(. ~ method, scales = "free_y", ncol = 2) +
  theme_bw() + 
  stat_compare_means(show.legend = F, 
                     label.x.npc = 0.25,
                     size = 3) + 
  scale_y_continuous(expand = c(0.2, 0)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.x = element_text(size = 12, face = 2)) + 
  labs(color = "Group") +
  xlab("") + ylab("Score") -> p

ggsave("fig/Figure_1.jpg", p, width = 6, height = 5, dpi = 300)