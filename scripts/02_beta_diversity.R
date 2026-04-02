
# 3. Beta diversity analysis

## 3.1 Bray-Curtis distance and PCoA

pslog <- transform_sample_counts(ps.3, function(x) log(1 + x))
out.pcoa.log.bray <- ordinate(pslog, method = "MDS", distance = "bray")
evals <- out.pcoa.log.bray$values$Eigenvalues
plot_ordination(pslog, out.pcoa.log.bray, color = "group") + 
  coord_fixed(sqrt(evals[2]/evals[1])) -> p
p$data %>% rownames_to_column("sample_id") %>% 
  dplyr::select(sample_id, Axis.1, Axis.2) %>% 
  left_join(meta.info) -> pcoa.df

bray.mtx <- vegdist(t(as.matrix(otu_table(pslog))), "bray", na.rm = T)

## 3.2 Beta dispersion

group <- factor(sample_data(pslog)[["group"]], c("CCN", "CCP", "DYSN", "DYSP"))
bray.disp <- betadisper(bray.mtx, group)
#group <- unique(sample_data(pslog)[["sample"]])
group.lv <- c("CCN", "CCP", "DYSN", "DYSP")

jpeg("fig/Figure_2A.jpg", width = 8, height = 6, units = "in", res = 600, bg = "white")
plot(bray.disp, label = F, main = "")
legend("topleft", legend = group.lv, pch = 1:4, col = 1:length(group.lv))
invisible(dev.off())

## 3.3 PERMANOVA

as.data.frame(sample_data(pslog)) -> d
adonis.res <- adonis2(bray.mtx ~ sample, data = data.frame(sample = d$group))

## 3.4 Pairwise PERMANOVA

set.seed(123)
pair.ado.res <- pairwise.adonis(bray.mtx, d$group)

v <- c("CCN", "CCP", "DYSN", "DYSP")

gtools::permutations(4, 2, v, repeats.allowed = TRUE) %>% data.frame %>% 
  mutate(id.1 = map2_chr(X1, X2, ~ paste(c(.x, .y), collapse = "_"))) %>% 
  mutate(id.2 = map2_chr(X1, X2, ~ paste(sort(c(.x, .y)), collapse = "_"))) -> perm

pair.ado.res %>% 
  separate(pairs, c("var1", "var2"), sep = " vs ") %>% 
  mutate(id.2 = map2_chr(var1, var2, ~ paste(sort(c(.x, .y)), collapse = "_"))) -> ado

perm %>% left_join(ado) %>% 
  ggplot(aes(x = X1, y = X2)) +
  geom_tile(aes(fill = p.adjusted), color = "lightgrey") +
  geom_text(aes(label = round(p.adjusted, digits = 3)), color = "black") +
  scale_fill_gradient(high = scales::alpha("red", 0.7), low = scales::alpha("blue", 0.7), trans = "reverse", limits = c(0.05, 0), na.value = "white") +
  force_panelsizes(rows = unit(3, "in"), cols = unit(3, "in")) +
  coord_fixed() + theme_minimal() + xlab("") + ylab("") + labs(fill = "Adj. p-value") +
  theme(axis.text = element_text(size = 10),
        axis.text.x = element_text(size = 12, face = 2),
        axis.text.y = element_text(size = 12, face = 2)) +
  ggtitle("Pairwise PERMANOVA") -> p

ggsave("fig/Figure_2B.jpg", p, width = 5, height = 8, dpi = 300)