# 7 Empirical Presence–absence Interrelation

## 7.1 Calculate D1, D2, and Q for each taxon

d.1 %>% 
  dplyr::select(g.1, g.2, net.metrics) %>% 
  unnest(net.metrics) %>%
  left_join(tax_table(ps.ra) %>% data.frame %>% rownames_to_column("asv")) -> net.met.df 

tax_table(ps.2) %>% 
  as.data.frame %>% 
  rownames_to_column("asv") %>% 
  dplyr::select(asv, Kingdom:Species) -> tax.tbl

asv.abundance <- taxa_sums(ps.3)
abundance.threshold <- 0
ps.sub.filt <- prune_taxa(asv.abundance >= abundance.threshold, ps.2)

group.1 = c("DYS", "CC")
group.2 = c("N", "P")

calculate_q_epi <- function(taxon, otu_rel, threshold_quantile = 0.1) {
  
  present <- rownames(otu_rel)[otu_rel[[taxon]] > 0]
  absent <- rownames(otu_rel)[otu_rel[[taxon]] == 0]
  
  if (length(present) < 5 | length(absent) < 5) return(NA)
  
  otu_sub <- otu_rel[, setdiff(colnames(otu_rel), taxon)]
  
  dist_mat <- vegdist(otu_sub, method = "bray")
  dist_mat <- as.matrix(dist_mat)
  
  threshold <- quantile(dist_mat[upper.tri(dist_mat)], probs = threshold_quantile)
  adj_mat <- dist_mat < threshold
  
  diag(adj_mat) <- 0
  g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)
  
  membership <- ifelse(rownames(otu_sub) %in% present, 1, 0)
  
  tryCatch({
    q_val <- modularity(g, membership)
    return(q_val)
  }, error = function(e) {
    return(NA)
  })
}

calculate_d2_epi <- function(taxon, otu_rel) {
  
  present <- rownames(otu_rel)[otu_rel[[taxon]] > 0]
  absent <- rownames(otu_rel)[otu_rel[[taxon]] == 0]
  
  if (length(present) < 5 | length(absent) < 5) return(NA)
  
  otu_sub <- otu_rel[, setdiff(colnames(otu_rel), taxon)]
  
  present_mean <- colMeans(otu_sub[present, , drop = FALSE])
  absent_mean <- colMeans(otu_sub[absent, , drop = FALSE])
  
  d2 <- vegdist(rbind(present_mean, absent_mean), method = "bray")[1]
  return(d2)
}

expand.grid(g.1 = group.1, g.2 = group.2) %>%
  mutate(ps = pmap(list(g.1, g.2), ~ {
    
    r <- tryCatch({
      prune_samples(sample_data(ps.sub.filt)$group_2 == ..1 & 
                      sample_data(ps.sub.filt)$group_3 == ..2, 
                    ps.sub.filt) -> r
    }, error = function(e) {
      
      return(NULL)
    })
    return(r)
  }))  %>% 
  mutate(D1 = map(ps, ~ {
    ps <- .x
    
    otu_mat <- as(otu_table(ps), "matrix")
    if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)
    otu_mat <- as.data.frame(otu_mat)
    
    taxa_list <- colnames(otu_mat)
    
    otu_rel <- sweep(otu_mat, 1, rowSums(otu_mat), FUN = "/")
    
    bray_dist <- vegdist(otu_rel, method = "bray")
    
    dist_mat <- as.matrix(bray_dist)
    
    epi_d1 <- data.frame(taxon = taxa_list, D1 = NA)
    
    for (i in seq_along(taxa_list)) {
      taxon <- taxa_list[i]
      
      present_samples <- rownames(otu_rel)[otu_rel[[taxon]] > 0]
      absent_samples <- rownames(otu_rel)[otu_rel[[taxon]] == 0]
      
      if (length(present_samples) < 5 | length(absent_samples) < 5) next
      
      d_sub <- dist_mat[present_samples, absent_samples, drop = FALSE]
      
      epi_d1$D1[i] <- mean(d_sub)
    }
    
    epi_d1 %>% arrange(desc(D1)) %>% return
  })) %>% 
  mutate(D2 = map(ps, ~ {
    otu <- as(otu_table(.x), "matrix")
    if (taxa_are_rows(.x)) otu <- t(otu)
    otu <- as.data.frame(otu)
    
    otu_rel <- sweep(otu, 1, rowSums(otu), FUN = "/")
    
    d2_epi_df <- data.frame(
      taxon = colnames(otu_rel),
      D2 = NA
    )
    
    for (i in seq_along(d2_epi_df$taxon)) {
      taxon <- d2_epi_df$taxon[i]
      d2_epi_df$D2[i] <- calculate_d2_epi(taxon, otu_rel)
    }
    
    return(d2_epi_df)
  })) %>% 
  mutate(q.value = map(ps, ~ {
    otu <- as(otu_table(.x), "matrix")
    if (taxa_are_rows(.x)) otu <- t(otu)
    otu <- as.data.frame(otu)
    
    otu_rel <- sweep(otu, 1, rowSums(otu), FUN = "/")
    
    q_epi_df <- data.frame(
      taxon = colnames(otu_rel),
      Q = NA
    )
    
    for (i in seq_along(q_epi_df$taxon)) {
      taxon <- q_epi_df$taxon[i]
      q_val <- calculate_q_epi(taxon, otu_rel)
      q_epi_df$Q[i] <- q_val
    }
    return(q_epi_df)
  })) -> key.taxa.df

key.taxa.df %>% 
  mutate(d1.d2 = map2(D1, D2, ~ {
    .x %>% left_join(.y)
  })) %>% 
  dplyr::select(g.1, g.2, d1.d2) %>% 
  unnest(d1.d2) %>% 
  dplyr::rename(asv = taxon) -> d1.d2

net.met.df %>% 
  left_join(d1.d2) -> summary.tbl

key.taxa.df %>% 
  mutate(alpha.df = map(ps, ~ {
    ps <- .x
    
    otu_mat <- as(otu_table(ps), "matrix")
    if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)  # ensure samples are rows
    otu_mat <- as.data.frame(otu_mat)
    
    taxa_list <- colnames(otu_mat)
    
    alpha.df <- data.frame(Shannon = numeric(), group = character(), taxon = character())
    
    for (i in seq_along(taxa_list)) {
      taxon <- taxa_list[i]
      
      # Define presence and absence groups
      present_samples <- rownames(otu_mat)[otu_mat[[taxon]] > 0]
      absent_samples <- rownames(otu_mat)[otu_mat[[taxon]] == 0]
      
      if (length(present_samples) < 5 | length(absent_samples) < 5) next
      
      ps.pr <- prune_samples(present_samples, ps)
      ps.ab <- prune_samples(absent_samples, ps)
      
      estimate_richness(ps.pr, measures=c("Shannon")) %>% 
        mutate(group = "Present") -> alpha.pr
      
      estimate_richness(ps.ab, measures=c("Shannon")) %>%
        mutate(group = "Absent") -> alpha.ab
      
      alpha.pr %>%
        bind_rows(alpha.ab) %>%
        mutate(taxon = taxon) -> r
      
      alpha.df <- bind_rows(alpha.df, r)
    }
    
    return(alpha.df)
  })) -> alpha.ds

alpha.ds %>% 
  dplyr::select(g.1, g.2, alpha.df) %>%
  unnest(alpha.df) -> alpha.tbl

## 7.2 Keystone taxa by D1 and Degree

summary.tbl %>% 
  filter(g.2 == "N") %>% 
  mutate(group.id = glue("{g.1}{g.2}")) %>% 
  mutate(group.id = factor(group.id, c("DYSN", "CCN"))) %>% 
  mutate(m.id = glue("{Order} {Family}\n{Genus} {Species}")) %>%
  mutate(im = sqrt(D1^2+Degree^2)) -> d

d %>% 
  group_by(group.id) %>%
  slice_max(im, n = 5) -> label.d

label.d -> key.tax

### 7.2.1 D1 and Degree 

d %>% 
  ggplot(aes(x = D1, y = Degree, fill = Eigen, size = Betweenness)) +
  geom_point(shape = 21, alpha = 0.7) +
  geom_label_repel(data = label.d, aes(label = m.id), show.legend = F, size = 3, fill = scales::alpha("white", 0.6),
                   nudge_x = 0.12, nudge_y = 0.1, direction = "y", segment.size = 0.2, box.padding = 1.1) +
  facet_wrap(~ group.id, scales = "free") +
  scale_fill_gradient(low = "blue", high = "red") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 15, face = 2)) -> fig.6.top

### 7.2.2 Effect on alpha diversity

compare.set <- list(c("Absent", "Present"))

alpha.tbl %>% 
  inner_join(key.tax %>% 
               dplyr::select(g.1, g.2, taxon = asv, Genus, Species)) %>%
  mutate(group.id = glue("{g.1}{g.2}")) %>%
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  mutate(group.id = factor(group.id, c("DYSN", "CCN"))) %>% 
  ggplot(aes(x = group, y = Shannon)) +
  geom_boxplot(fill = NA, outlier.shape = NA, color = "darkgrey") +
  geom_jitter(aes(color = group), height = 0, width = 0.2, size = 1.5, alpha = 0.5) +
  stat_compare_means(comparisons = compare.set, size = 3, vjust = -0.1) +
  facet_nested_wrap(~ group.id + m.id, scales = "free", ncol = 5, nest_line = element_line(),
                    resect = unit(0.93, "npc")) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 10, face = 2),
        strip.text.y = element_text(size = 10, face = 2, angle = 0),
        legend.position = "none") +
  labs(x = NULL, y = "Shannon Diversity Index") -> fig.8.top

### 7.2.3 Effect on beta diversity

key.tax %>% 
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  arrange(g.1, g.2, m.id) %>%
  dplyr::select(g.1, g.2, asv, m.id) %>% 
  left_join(key.taxa.df) %>% 
  mutate(beta.p = pmap(list(ps, asv, m.id), ~ {
    otu_mat <- as(otu_table(..1), "matrix")
    if (taxa_are_rows(..1)) otu_mat <- t(otu_mat) 
    otu_mat <- as.data.frame(otu_mat)
    
    otu_rel <- sweep(otu_mat, 1, rowSums(otu_mat), FUN = "/")
    
    bray_dist <- vegdist(otu_rel, method = "bray")
    
    pcoa_res <- cmdscale(bray_dist, k = 2)
    
    present_samples <- rownames(otu_rel)[otu_rel[[..2]] > 0]
    absent_samples <- rownames(otu_rel)[otu_rel[[..2]] == 0]
    
    pcoa_res %>% 
      as_tibble(rownames = "sample.id") %>% 
      mutate(group = ifelse(sample.id %in% present_samples, "Present", "Absent")) %>% 
      mutate(group = factor(group, c("Absent", "Present"))) %>% 
      complete(group) %>% 
      ggplot(aes(x = V1, y = V2, color = group)) +
      geom_point(size = 2) +
      ggtitle(..3) -> p
    
    return(p)
  })) -> beta.plots

wrap_plots(beta.plots$beta.p, ncol = 5) +
  plot_layout(guides = "collect") & 
  theme(legend.position = 'bottom',
        plot.title = element_text(size = 12, face = 2, hjust = 0.5)) &
  labs(color = "Group") -> fig.9.top

### 7.2.4 Degree and eigen centrality in sample groups

key.tax %>% 
  mutate(cor.p = map(asv, ~ {
    tax_table(ps.ra) %>% data.frame %>% rownames_to_column("asv") -> tax.tbl
    
    tax.tbl %>% filter(asv == .x) %>% mutate(m.id = glue("{Genus} {Species}")) %>% pull(m.id) -> title
    
    d.1 %>% 
      dplyr::select(g.1, g.2, net.metrics) %>% 
      unnest(net.metrics) %>%
      left_join(tax.tbl) %>%
      ggplot(aes(x = Degree, y = Eigen)) +
      geom_point(size = 1, color = "lightgrey") +
      geom_point(data = . %>% filter(asv == .x), aes(x = Degree, y = Eigen), color = "red", size = 1) +
      facet_grid(g.2 ~ g.1) +
      #scale_x_log10() +
      labs(x = "Degree", y = "Eigen centrality", title = title) +
      theme(strip.background = element_blank(),
            strip.text.x = element_text(size = 15, face = 2),
            strip.text.y = element_text(size = 15, face = 2, angle = 0),
            plot.title = element_text(size = 14, face = 2, hjust = 0.5))
  })) -> cor.p.tbl

cor.p.tbl$cor.p[[1]] -> p

ggsave("fig/Figure_5B.jpg", p, width = 6, height = 3, dpi = 300)

## 7.3 Keystone taxa by D2 and Degree

summary.tbl %>% 
  filter(g.2 == "N") %>% 
  mutate(group.id = glue("{g.1}{g.2}")) %>% 
  mutate(group.id = factor(group.id, c("DYSN", "CCN"))) %>% 
  mutate(m.id = glue("{Order} {Family}\n{Genus} {Species}")) %>%
  mutate(im = sqrt(D2^2+Degree^2)) -> d

d %>% 
  group_by(group.id) %>%
  slice_max(im, n = 5) -> label.d

label.d -> key.tax

### 7.3.1 D2 and Degree

d %>% 
  ggplot(aes(x = D2, y = Degree, fill = Eigen, size = Betweenness)) +
  geom_point(shape = 21, alpha = 0.7) +
  geom_label_repel(data = label.d, aes(label = m.id), show.legend = F, size = 3, fill = scales::alpha("white", 0.6),
                   nudge_x = 0.3, nudge_y = 20, direction = "y", segment.size = 0.2, box.padding = 0.4) +
  facet_wrap(~ group.id, scales = "free") +
  scale_fill_gradient(low = "blue", high = "red") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 15, face = 2)) -> fig.7.top

### 7.3.2 Effect on alpha diversity

compare.set <- list(c("Absent", "Present"))

alpha.tbl %>% 
  #filter(taxon %in% unique(key.tax$asv), g.2 == "N") %>% 
  inner_join(key.tax %>% 
               dplyr::select(g.1, g.2, taxon = asv, Genus, Species)) %>%
  mutate(group.id = glue("{g.1}{g.2}")) %>%
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  mutate(group.id = factor(group.id, c("DYSN", "CCN"))) %>% 
  ggplot(aes(x = group, y = Shannon)) +
  geom_boxplot(fill = NA, outlier.shape = NA, color = "darkgrey") +
  geom_jitter(aes(color = group), height = 0, width = 0.2, size = 1.5, alpha = 0.5) +
  stat_compare_means(comparisons = compare.set, size = 3, vjust = -0.1) +
  facet_nested_wrap(~ group.id + m.id, scales = "free", ncol = 5, nest_line = element_line(),
                    resect = unit(0.93, "npc")) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 10, face = 2),
        strip.text.y = element_text(size = 10, face = 2, angle = 0),
        legend.position = "none") +
  labs(x = NULL, y = "Shannon Diversity Index")

### 7.3.3 Effect on beta diversity

key.tax %>% 
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  arrange(g.1, g.2, m.id) %>%
  dplyr::select(g.1, g.2, asv, m.id) %>% 
  left_join(key.taxa.df) %>% 
  mutate(beta.p = pmap(list(ps, asv, m.id), ~ {
    otu_mat <- as(otu_table(..1), "matrix")
    if (taxa_are_rows(..1)) otu_mat <- t(otu_mat)  # ensure samples are rows
    otu_mat <- as.data.frame(otu_mat)
    
    # Ensure binary presence/absence table for target taxon
    #c(head(key.taxa.df$D1[[1]], n = 1)$taxon, tailkey.taxa.df$D1[[1]], n = 1)$taxon) -> taxa_list
    
    # Optional: normalize to relative abundance
    otu_rel <- sweep(otu_mat, 1, rowSums(otu_mat), FUN = "/")
    
    bray_dist <- vegdist(otu_rel, method = "bray")
    
    pcoa_res <- cmdscale(bray_dist, k = 2)
    
    present_samples <- rownames(otu_rel)[otu_rel[[..2]] > 0]
    absent_samples <- rownames(otu_rel)[otu_rel[[..2]] == 0]
    
    pcoa_res %>% 
      as_tibble(rownames = "sample.id") %>% 
      mutate(group = ifelse(sample.id %in% present_samples, "Present", "Absent")) %>% 
      mutate(group = factor(group, c("Absent", "Present"))) %>% 
      complete(group) %>% 
      ggplot(aes(x = V1, y = V2, color = group)) +
      geom_point(size = 2) +
      ggtitle(..3) -> p
    
    return(p)
  })) -> beta.plots

wrap_plots(beta.plots$beta.p, ncol = 5) +
  plot_layout(guides = "collect") & 
  theme(legend.position = 'bottom',
        plot.title = element_text(size = 12, face = 2, hjust = 0.5)) &
  labs(color = "Group")

### 7.3.4 Degree and eigen centrality in sample groups

key.tax %>% 
  mutate(cor.p = map(asv, ~ {
    tax_table(ps.ra) %>% data.frame %>% rownames_to_column("asv") -> tax.tbl
    
    tax.tbl %>% filter(asv == .x) %>% mutate(m.id = glue("{Genus} {Species}")) %>% pull(m.id) -> title
    
    d.1 %>% 
      dplyr::select(g.1, g.2, net.metrics) %>% 
      unnest(net.metrics) %>%
      left_join(tax.tbl) %>%
      ggplot(aes(x = Degree, y = Eigen)) +
      geom_point(size = 1, color = "lightgrey") +
      geom_point(data = . %>% filter(asv == .x), aes(x = Degree, y = Eigen), color = "red", size = 1) +
      facet_grid(g.2 ~ g.1) +
      #scale_x_log10() +
      labs(x = "Degree", y = "Eigen centrality", title = title) +
      theme(strip.background = element_blank(),
            strip.text.x = element_text(size = 15, face = 2),
            strip.text.y = element_text(size = 15, face = 2, angle = 0),
            plot.title = element_text(size = 14, face = 2, hjust = 0.5))
  })) -> cor.p.tbl

## 7.4 Disruptor taxa by D1 and Degree

summary.tbl %>% 
  filter(g.2 == "P") %>% 
  mutate(group.id = glue("{g.1}{g.2}")) %>% 
  mutate(group.id = factor(group.id, c("DYSP", "CCP"))) %>% 
  mutate(m.id = glue("{Order} {Family}\n{Genus} {Species}")) -> d

d %>% 
  group_by(group.id) %>%
  mutate(D2.scale = scale(D2), Degree.scale = scale(Degree),
         disruptor.score = D2.scale - Degree.scale) %>% 
  slice_max(disruptor.score, n = 5) -> label.d

label.d -> dis.tax

### 7.4.1 D1 and Degree

d %>% 
  ggplot(aes(x = D2, y = Degree, fill = Eigen, size = Betweenness)) +
  geom_point(shape = 21, alpha = 0.7) +
  geom_label_repel(data = label.d, aes(label = m.id), show.legend = F, size = 3, fill = scales::alpha("white", 0.6),
                   nudge_x = 0.3, nudge_y = -1, direction = "y", segment.size = 0.2, box.padding = 0.7) +
  facet_wrap(~ group.id, scales = "free") +
  scale_fill_gradient(low = "blue", high = "red") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.02))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 15, face = 2)) -> fig.7.bottom

### 7.4.2 Effect on alpha diversity

alpha.tbl %>% 
  #filter(taxon %in% unique(key.tax$asv), g.2 == "N") %>% 
  inner_join(dis.tax %>% 
               dplyr::select(g.1, g.2, taxon = asv, Genus, Species)) %>%
  mutate(group.id = glue("{g.1}{g.2}")) %>%
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  mutate(group.id = factor(group.id, c("DYSP", "CCP"))) %>% 
  ggplot(aes(x = group, y = Shannon)) +
  geom_boxplot(fill = NA, outlier.shape = NA, color = "darkgrey") +
  geom_jitter(aes(color = group), height = 0, width = 0.2, size = 1.5, alpha = 0.5) +
  stat_compare_means(comparisons = compare.set, size = 3, vjust = -0.1) +
  facet_nested_wrap(~ group.id + m.id, scales = "free", ncol = 5, nest_line = element_line(),
                    resect = unit(0.93, "npc")) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 10, face = 2),
        strip.text.y = element_text(size = 10, face = 2, angle = 0),
        legend.position = "none") +
  labs(x = NULL, y = "Shannon Diversity Index")

### 7.4.3 Effect on beta diversity

dis.tax %>% 
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  arrange(g.1, g.2, m.id) %>%
  dplyr::select(g.1, g.2, asv, m.id) %>% 
  left_join(key.taxa.df) %>% 
  mutate(beta.p = pmap(list(ps, asv, m.id), ~ {
    otu_mat <- as(otu_table(..1), "matrix")
    if (taxa_are_rows(..1)) otu_mat <- t(otu_mat)  # ensure samples are rows
    otu_mat <- as.data.frame(otu_mat)
    
    # Ensure binary presence/absence table for target taxon
    #c(head(key.taxa.df$D1[[1]], n = 1)$taxon, tailkey.taxa.df$D1[[1]], n = 1)$taxon) -> taxa_list
    
    # Optional: normalize to relative abundance
    otu_rel <- sweep(otu_mat, 1, rowSums(otu_mat), FUN = "/")
    
    bray_dist <- vegdist(otu_rel, method = "bray")
    
    pcoa_res <- cmdscale(bray_dist, k = 2)
    
    present_samples <- rownames(otu_rel)[otu_rel[[..2]] > 0]
    absent_samples <- rownames(otu_rel)[otu_rel[[..2]] == 0]
    
    pcoa_res %>% 
      as_tibble(rownames = "sample.id") %>% 
      mutate(group = ifelse(sample.id %in% present_samples, "Present", "Absent")) %>% 
      mutate(group = factor(group, c("Absent", "Present"))) %>% 
      complete(group) %>% 
      ggplot(aes(x = V1, y = V2, color = group)) +
      geom_point(size = 2) +
      ggtitle(..3) -> p
    
    return(p)
  })) -> beta.plots

wrap_plots(beta.plots$beta.p, ncol = 5) +
  plot_layout(guides = "collect") & 
  theme(legend.position = 'bottom',
        plot.title = element_text(size = 12, face = 2, hjust = 0.5)) &
  labs(color = "Group")

### 7.4.4 Degree and eigen centrality in sample groups

dis.tax %>% 
  mutate(cor.p = map(asv, ~ {
    tax_table(ps.ra) %>% data.frame %>% rownames_to_column("asv") -> tax.tbl
    
    tax.tbl %>% filter(asv == .x) %>% mutate(m.id = glue("{Genus} {Species}")) %>% pull(m.id) -> title
    
    d.1 %>% 
      dplyr::select(g.1, g.2, net.metrics) %>% 
      unnest(net.metrics) %>%
      left_join(tax.tbl) %>%
      ggplot(aes(x = Degree, y = Eigen)) +
      geom_point(size = 1, color = "lightgrey") +
      geom_point(data = . %>% filter(asv == .x), aes(x = Degree, y = Eigen), color = "red", size = 1) +
      facet_grid(g.2 ~ g.1) +
      #scale_x_log10() +
      labs(x = "Degree", y = "Eigen centrality", title = title) +
      theme(strip.background = element_blank(),
            strip.text.x = element_text(size = 15, face = 2),
            strip.text.y = element_text(size = 15, face = 2, angle = 0),
            plot.title = element_text(size = 14, face = 2, hjust = 0.5))
  })) -> cor.p.tbl

## 7.5 Disruptor taxa by D2 and Degree

summary.tbl %>% 
  filter(g.2 == "P") %>% 
  mutate(group.id = glue("{g.1}{g.2}")) %>% 
  mutate(group.id = factor(group.id, c("DYSP", "CCP"))) %>% 
  mutate(m.id = glue("{Order} {Family}\n{Genus} {Species}")) -> d

d %>% 
  group_by(group.id) %>%
  mutate(D1.scale = scale(D1), Degree.scale = scale(Degree),
         disruptor.score = D1.scale - Degree.scale) %>% 
  slice_max(disruptor.score, n = 5) -> label.d

label.d -> dis.tax

### 7.5.1 D2 and Degree

d %>% 
  ggplot(aes(x = D1, y = Degree, fill = Eigen, size = Betweenness)) +
  geom_point(shape = 21, alpha = 0.7) +
  geom_label_repel(data = label.d, aes(label = m.id), show.legend = F, size = 3, fill = scales::alpha("white", 0.6),
                   nudge_x = 0.1, nudge_y = -1, direction = "y", segment.size = 0.2, box.padding = 0.7) +
  facet_wrap(~ group.id, scales = "free") +
  scale_fill_gradient(low = "blue", high = "red") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.02))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 15, face = 2)) -> fig.6.bottom

### 7.5.2 Effect on alpha diversity

alpha.tbl %>% 
  #filter(taxon %in% unique(key.tax$asv), g.2 == "N") %>% 
  inner_join(dis.tax %>% 
               dplyr::select(g.1, g.2, taxon = asv, Genus, Species)) %>%
  mutate(group.id = glue("{g.1}{g.2}")) %>%
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  mutate(group.id = factor(group.id, c("DYSP", "CCP"))) %>% 
  ggplot(aes(x = group, y = Shannon)) +
  geom_boxplot(fill = NA, outlier.shape = NA, color = "darkgrey") +
  geom_jitter(aes(color = group), height = 0, width = 0.2, size = 1.5, alpha = 0.5) +
  stat_compare_means(comparisons = compare.set, size = 3, vjust = -0.1) +
  facet_nested_wrap(~ group.id + m.id, scales = "free", ncol = 5, nest_line = element_line(),
                    resect = unit(0.93, "npc")) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 10, face = 2),
        strip.text.y = element_text(size = 10, face = 2, angle = 0),
        legend.position = "none") +
  labs(x = NULL, y = "Shannon Diversity Index") -> fig.8.bottom

### 7.5.3 Effect on beta diversity

dis.tax %>% 
  mutate(m.id = glue("{Genus}\n{Species}")) %>%
  arrange(g.1, g.2, m.id) %>%
  dplyr::select(g.1, g.2, asv, m.id) %>% 
  left_join(key.taxa.df) %>% 
  mutate(beta.p = pmap(list(ps, asv, m.id), ~ {
    otu_mat <- as(otu_table(..1), "matrix")
    if (taxa_are_rows(..1)) otu_mat <- t(otu_mat)  # ensure samples are rows
    otu_mat <- as.data.frame(otu_mat)
    
    # Ensure binary presence/absence table for target taxon
    #c(head(key.taxa.df$D1[[1]], n = 1)$taxon, tailkey.taxa.df$D1[[1]], n = 1)$taxon) -> taxa_list
    
    # Optional: normalize to relative abundance
    otu_rel <- sweep(otu_mat, 1, rowSums(otu_mat), FUN = "/")
    
    bray_dist <- vegdist(otu_rel, method = "bray")
    
    pcoa_res <- cmdscale(bray_dist, k = 2)
    
    present_samples <- rownames(otu_rel)[otu_rel[[..2]] > 0]
    absent_samples <- rownames(otu_rel)[otu_rel[[..2]] == 0]
    
    pcoa_res %>% 
      as_tibble(rownames = "sample.id") %>% 
      mutate(group = ifelse(sample.id %in% present_samples, "Present", "Absent")) %>% 
      mutate(group = factor(group, c("Absent", "Present"))) %>% 
      complete(group) %>% 
      ggplot(aes(x = V1, y = V2, color = group)) +
      geom_point(size = 2) +
      ggtitle(..3) -> p
    
    return(p)
  })) -> beta.plots

wrap_plots(beta.plots$beta.p, ncol = 5) +
  plot_layout(guides = "collect") & 
  theme(legend.position = 'bottom',
        plot.title = element_text(size = 12, face = 2, hjust = 0.5)) &
  labs(color = "Group") -> fig.9.bottom

fig.7 <- (fig.7.top / fig.7.bottom) + plot_layout(guides = "collect") & 
  scale_fill_gradient(low = "blue", high = "red", limits = c(0, 1)) &
  scale_size_continuous(limits = c(0, 3000))

ggsave("fig/Figure_7.jpg", fig.7, width = 12, height = 10, dpi = 300)

fig.8 <- fig.8.top / fig.8.bottom

ggsave("fig/Figure_8.jpg", fig.8, width = 12, height = 10, dpi = 300)

fig.9 <- fig.9.top / fig.9.bottom

ggsave("fig/Figure_9.jpg", fig.9, width = 12, height = 10, dpi = 300)