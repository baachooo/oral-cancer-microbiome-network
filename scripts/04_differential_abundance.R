# 5 Differential abundance analysis

## 5.1 Set cutoffs

log2fc.cut <- log(2)
pvalue.cut <- 0.05

## 5.2 DESeq2

ps.sub <- subset_samples(ps.3, group_2 == "CC")
ps.sub <- transform_sample_counts(ps.sub, function(x){ x + 1 })

sample_data(ps.sub) %>% as_tibble(rownames = "SampleID") -> meta.sub

dds <- phyloseq_to_deseq2(ps.sub, design = ~ group)
dds$group <- relevel(dds$group, ref = "CCN")
trans.mtx <- varianceStabilizingTransformation(dds) %>% assay %>% data.frame

dds <- DESeq(dds, test = "Wald", fitType = "parametric")

tibble(result.name = resultsNames(dds)[-1]) %>% 
  mutate(compare.set = gsub("group_", "", result.name)) %>% 
  mutate(da.res = map(result.name, ~ results(dds, name = .x))) %>% 
  mutate(da.table = map(da.res, ~ .x %>% as_tibble(rownames = "asv") %>% 
                          dplyr::select(asv, log2fc = log2FoldChange, adj.pval = padj) %>% 
                          left_join(tax_table(ps) %>% data.frame %>% rownames_to_column("asv")))) -> da.0

fn.get.sig.da <- function(da.table, compare.set) {
  da.table %>% 
    filter(abs(log2fc) > log2fc.cut & adj.pval < pvalue.cut) %>% 
    mutate(set.id = paste0(compare.set, ifelse(log2fc > 0, "_up", "_down"))) %>% 
    dplyr::select(set.id, asv)
}

da.0 %>% mutate(da.sig = map2(da.table, compare.set, ~ fn.get.sig.da(.x, .y))) -> da.1
da.1 %>% 
  unnest(da.sig) %>% 
  dplyr::select(set.id, asv) %>% 
  mutate(set.id = paste0("group_", set.id)) %>% 
  group_by(set.id) %>% 
  summarise(asvs = list(asv)) -> da.sig.tbl

da.sig.list <- da.sig.tbl$asvs
names(da.sig.list) <- da.sig.tbl$set.id
whole.da.sig.list <- da.sig.list

## 5.3 Volcano plot

fn.da.volcano <- function(da.table, deg.name, label.query = "none", label.rank.cut = 10, x.nudge = 5,
                          search.query = "^none$", label.all.sig = F, p.h = 2.5, p.w = 7.5) {
  da.table <- da.table %>% filter(!is.na(adj.pval))
  total.da.n <- nrow(da.table)
  sig.da <- da.table %>% filter(abs(log2fc) > log2fc.cut & adj.pval < pvalue.cut)
  sig.da.n <- nrow(sig.da)
  sig.da.up.n <- nrow(sig.da[sig.da$log2fc > 0,])
  sig.da.dn.n <- nrow(sig.da[sig.da$log2fc < 0,])
  
  if(label.all.sig) label.query <- c(label.query, sig.da$asv)
  
  da.table %>% 
    mutate(sig = case_when(
      adj.pval > pvalue.cut ~ "Not sig", 
      log2fc > log2fc.cut ~ "Sig up",
      log2fc < -log2fc.cut ~ "Sig down",
      T ~ "Not sig")) %>%
    mutate(sig = factor(sig, levels = c("Sig up", "Sig down", "Not sig"))) %>% 
    group_by(sig) %>% 
    mutate(group.rank = rank(adj.pval)) %>% 
    ungroup %>% 
    mutate(do.label = ifelse(((asv %in% label.query)|grepl(search.query, asv, ignore.case = T)) & group.rank <= label.rank.cut, T, F)) -> d
  
  d %>% 
    ggplot(aes(x = log2fc, y = -log10(adj.pval), color = sig)) +
    geom_hline(yintercept = -log10(pvalue.cut), linetype = 2, color = "blue") +
    geom_vline(xintercept = c(-log2fc.cut, log2fc.cut), linetype = 2, color = "blue") +
    geom_point(shape = 16, show.legend = T) + 
    xlab(deg.name) + 
    ylab(expression(-Log[2]*" p-Value")) +
    ggtitle(sprintf("Total = %d\nSignificant = %d\nSig. Up = %d, Sig. Down = %d", 
                    total.da.n, sig.da.n, sig.da.up.n, sig.da.dn.n)) +
    theme_bw() +
    scale_color_manual(values = c("Sig up" = "red", "Sig down" = "blue", "Not sig" = "grey")) -> p
  
  lim.x <- ifelse(abs(max(d$log2fc)) > abs(min(d$log2fc)), abs(max(d$log2fc)), abs(min(d$log2fc))) 
  
  p <- p + xlim(-lim.x, lim.x)
  
  if(grepl("/|_vs_", deg.name)) {
    nu <- strsplit(deg.name, "/|_vs_")[[1]][1]
    de <- strsplit(deg.name, "/|_vs_")[[1]][2]
    p <- p + xlab(bquote(bold(Log[2]*frac(.(nu), .(de)))))
  }
  
  if(sum(d$do.label) > 0) {
    p + scale_x_continuous(expand = expansion(mult = 1.5), limits = c(-lim.x, lim.x)) -> p
    
    p + geom_point(data = subset(d, do.label), color = "black", stroke = 1, shape = 21, show.legend = F) +
      geom_label_repel(data = subset(d, do.label), aes(label = ifelse(do.label & log2fc > 0, str_wrap(as.character(glue("{Class} {Order} {Family} {Genus} {Species}")), width = 50), NA), fill = Phylum), 
                       segment.color = "black", segment.alpha = 0.5,
                       nudge_y = 3, nudge_x = x.nudge, direction = "y", box.padding = 0.7,
                       show.legend = T, size = 3, fontface = 2, color = "black", max.overlaps = Inf) +
      geom_label_repel(data = subset(d, do.label), aes(label = ifelse(do.label & log2fc < 0, str_wrap(as.character(glue("{Class} {Order} {Family} {Genus} {Species}")), width = 50), NA), fill = Phylum), 
                       segment.color = "black", segment.alpha = 0.5,
                       nudge_y = 3, nudge_x = -x.nudge, direction = "y", box.padding = 0.7, 
                       show.legend = T, size = 3, fontface = 2, color = "black", max.overlaps = Inf) -> p
  }
  
  p <- p + guides(fill = guide_legend(title = "Phylum"),
                  color = "none")
  
  p <- p + force_panelsizes(rows = unit(p.h, "in"),
                            cols = unit(p.w, "in"))
  
  return(p)
}

map2(da.0$da.table, da.0$compare.set, 
     ~ fn.da.volcano(.x, .y, x.nudge = 15, label.all.sig = T, label.rank.cut = 10, p.h = 6)) -> volcano.ds
wrap_plots(volcano.ds) & xlim(-30, 30) -> p

ggsave("fig/Figure_3B.jpg", p, width = 10, height = 8, dpi = 300)