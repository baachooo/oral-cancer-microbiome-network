# 6 Co-occurrence network analysis

## 6.1 Network construction

asv.abundance <- taxa_sums(ps.3)
abundance.threshold <- 0
ps.sub.filt <- prune_taxa(asv.abundance >= abundance.threshold, ps.2)

group.1 = c("DYS", "CC")
group.2 = c("N", "P")

expand.grid(g.1 = group.1, g.2 = group.2) %>%
  mutate(ps = pmap(list(g.1, g.2), ~ {
    r <- tryCatch({
      prune_samples(sample_data(ps.sub.filt)$group_2 == ..1 & 
                      sample_data(ps.sub.filt)$group_3 == ..2, 
                    ps.sub.filt) -> r
    }, error = function(e) {
      #print(e)
      return(NULL)
    })
    return(r)
  }))  %>% 
  mutate(co.occur.net = map(ps, ~ {
    #print(.x)
    if(is.null(.x)) return(NULL)
    
    r <- tryCatch({
      .x %>% 
        otu_table %>% 
        as.matrix %>% t %>% 
        rcorr(type = "spearman") -> cor.res
      
      cor.res$r -> cor
      cor.res$P -> pval
      
      cor[abs(cor) < 0.3] <- NA
      cor[pval > 0.05] <- NA
      diag(cor) <- NA
      
      cor[is.na(cor)] <- 0
      
      graph.adjacency(cor,
                      mode = "undirected", weighted = TRUE, diag = FALSE) -> r
      
      E(r)$sign <- ifelse(E(r)$weight > 0, "positive", "negative")
      E(r)$weight <- abs(E(r)$weight)
      
      comm <- cluster_louvain(r)
      V(r)$module <- membership(comm)
      V(r)$degree <- degree(r)
      return(r)
    }, error = function(e) {
      #print(e)
      return(NULL)
    })
    return(r)
  })) %>%
  mutate(net.metrics = map(co.occur.net, ~ {
    if(is.null(.x)) return(NULL)
    rm.na.net <- .x
    E(rm.na.net)$weight[is.na(E(rm.na.net)$weight)|is.nan(E(rm.na.net)$weight)] <- 0
    
    data.frame(
      Degree = degree(.x),
      Betweenness = betweenness(.x),
      Closeness = closeness(.x),
      Eigen = eigen_centrality(.x)$vector,
      ClusteringCoefficient = transitivity(.x, type = "local")
    ) %>% rownames_to_column("asv")
  })) -> d.0

null.d <- data.frame(x = 0.5, y = 0.5, label = "No result")

null.plot <- ggplot(null.d, aes(x = x, y = y, label = label)) +
  geom_text(size = 8, fontface = "bold") +
  theme_void() +  
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  xlim(0, 1) + ylim(0, 1)

d.0 %>% 
  mutate(plot = pmap(list(ps, co.occur.net, g.1, g.2), ~ {
    if(is.null(..2)) return(null.plot +
                              ggtitle(sprintf("%s %s", ..3, ..4)))
    
    tax_table(..1) %>% as.data.frame %>% rownames_to_column("name") -> tax.d
    
    asv.sum <- as.matrix(otu_table(.x) %>% t) %>% colSums
    
    asv.sum / sum(asv.sum) * 100 -> asv.per
    
    ..2 %>% 
      as_tbl_graph -> graph.d
    
    graph.d <- as_tbl_graph(delete_vertices(graph.d, V(graph.d)[degree(graph.d) == 0]))
    
    graph.d %>% 
      activate("edges") %>%
      filter(!is.na(weight)) %>%
      activate("nodes") %>%
      mutate(size = asv.per[name]) %>%
      left_join(tax.d, by = c("name" = "name")) %>%
      ggraph(layout = "graphopt") +
      geom_edge_link(aes(color = sign, alpha = weight), edge_width = 0.2) +
      geom_node_point(aes(size = size, fill = factor(module)), shape = 21) +
      theme_void() +
      ggtitle(sprintf("%s%s", ..3, ..4)) +
      guides(fill = "none")
  })) -> d.1

d.1 %>% 
  pull(plot) %>%
  wrap_plots(ncol = 2, byrow = T) +
  plot_layout(guides = "collect") &
  scale_x_continuous(expand = expansion(mult = 0.1)) &
  scale_y_continuous(expand = expansion(mult = 0.1)) &
  scale_size_continuous(limits = c(10^-6, 40)) &
  scale_edge_alpha_continuous(limits = c(0.1, 1)) &
  labs(edge_alpha = "Size of\ncorrelation", size = "Average relative\nabundance (%)", edge_color = "Sign of\ncorrelation") &
  theme(plot.title = element_text(hjust = 0.5),
        panel.background = element_rect(color = "grey"),
        strip.text = element_text(size = 20, face = 2),
        legend.key = element_rect(color = "transparent"),
        plot.margin = margin(r = 0.1, l = 0.1, b = 0.1, t = 0.1, "in")) -> p

ggsave("fig/Figure_4.jpg", p, width = 12, height = 12, dpi = 300)

## 6.2 Analyze the relationship between degree and eigen centrality

d.1 %>% 
  dplyr::select(g.1, g.2, net.metrics) %>% 
  unnest(net.metrics) %>%
  left_join(tax_table(ps.ra) %>% data.frame %>% rownames_to_column("asv")) %>%
  ggplot(aes(x = Degree, y = Eigen)) +
  geom_point(aes(color = Phylum), size = 1) +
  stat_poly_eq(
    aes(label = paste(..rr.label.., sep = "~~~")),
    formula = y ~ x,
    parse = TRUE,
    size = 4.5
  ) +
  facet_grid(g.2 ~ g.1) +
  labs(x = "Degree", y = "Eigen centrality") +
  theme(strip.background = element_blank(),
        strip.text.x = element_text(size = 15, face = 2),
        strip.text.y = element_text(size = 15, face = 2, angle = 0)) -> p

ggsave("fig/Figure_5A.jpg", p, width = 6, height = 5, dpi = 300)