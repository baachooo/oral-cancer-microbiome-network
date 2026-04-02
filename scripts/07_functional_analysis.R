# 8 Functional analysis

## 8.1 Load Picrust2 results

dir_pic <- "data/picrust2_out"

f_PATH_contrib <- file.path(dir_pic, "path_abun_contrib.tsv.gz")

key.tax %>% ungroup %>% filter(g.1 == "DYS" & g.2 == "N") %>% mutate(cat = "keystone") %>% dplyr::select(cat, asv) -> key.asv
dis.tax %>% ungroup  %>% filter(g.1 == "CC" & g.2 == "P") %>% mutate(cat = "disruptor") %>% dplyr::select(cat, asv) -> dis.asv
rbind(key.asv, dis.asv) %>% 
  rbind(tibble(cat = "da_top", asv = "otu036")) %>% 
  rbind(tibble(cat = "disruptor", asv = "otu279")) -> boi

## 8.2 Load metacyc pathway information

read_delim("data/picrust2_data/metacyc_pathways_info.txt.gz", col_names = c("path.id", "path.name")) -> path.info

read_delim(f_PATH_contrib) %>% 
  inner_join(boi, by = c("taxon" = "asv")) %>%
  #filter(taxon %in% boi$asv) %>% 
  left_join(tax_table((ps.ra)) %>% data.frame %>% rownames_to_column("asv"), by = c("taxon" = "asv")) %>%
  left_join(sample_data(ps.ra) %>% data.frame %>% rownames_to_column("sample.id"), by = c("sample" = "sample.id")) %>%
  dplyr::rename(path.id = `function`) %>% 
  left_join(path.info) %>% 
  mutate(m.id = glue("{Genus}\n{Species}")) -> path.keystone

## 8.3 Pathway count

path.keystone %>% 
  group_by(cat, m.id, path.name) %>% 
  summarise(total = sum(genome_function_count)) %>% 
  slice_max(total, n = 20, with_ties = F) %>% 
  ungroup %>%
  filter(cat != "da_top") %>% 
  filter(!grepl("urinimassiliens|micra|constellatus", m.id)) %>% 
  mutate(cat = recode(cat, "keystone" = "Keystone", "disruptor" = "Disruptor")) %>% 
  ggplot(aes(x = total, y = reorder_within(path.name, total, within = list(cat, m.id)))) +
  geom_col(aes(fill = cat)) +
  scale_y_reordered() +
  #facet_nested_wrap( ~ cat + m.id, scales = "free", ncol = 3)
  facet_nested(factor(cat, c("Keystone", "Disruptor")) + m.id ~ ., scales = "free", nest_line = element_line(), solo_line = T, resect = unit(0.95, "npc")) +
  theme(strip.background = element_blank(),
        legend.position = "none",
        strip.text.x = element_text(size = 10, face = 2),
        strip.text.y = element_text(size = 10, face = 2, angle = 0, hjust = 0)) +
  labs(y = NULL, x = "Total pathway count") -> p

ggsave("fig/Figure_10.jpg", p, width = 10, height = 20, dpi = 300)