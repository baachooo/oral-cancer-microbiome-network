# 1. Data loading and preprocessing

## 1.1 Load data

dat.1 <- readxl::read_xlsx("data/processed/Taxonomy_abundance_count.xlsx", sheet = "Species") %>% 
  mutate(across(is.character, ~ gsub("^__", "", .x))) %>% 
  separate(Species, c(NA, "Species"), sep = " ")

colnames(dat.1) -> col.names

dat.2 <- dat.1 %>% filter(Kingdom != "")
for(i in which(col.names == "Phylum"):which(col.names == "Species")) {
  #print(i)
  dat.2[[i]] <- map2_chr(dat.2[[i]], dat.2[[i-1]],
                         ~ case_when(
                           grepl("unclassified", .y) ~ .y,
                           is.na(.x) & !grepl("unclassified", .y) ~ paste0("unclassified ", .y),
                           T ~ .x
                         ))
}

dat <- dat.2

## 1.2 Meta information

tibble(sample_id = colnames(dat)[-1:-7]) %>% 
  mutate(sample_id = gsub("dyaplasia", "dysplasia", sample_id)) %>% 
  mutate(sample_id = gsub("MJOCC", "MJOSCC", sample_id)) %>% 
  mutate(group = case_when(
    str_detect(sample_id, "CCP|CISP") ~ "CCP",
    str_detect(sample_id, "CCN|CISN") ~ "CCN",
    str_detect(sample_id, "dysplasiaP|DYSP|dyaplasiaP") ~ "DYSP",
    str_detect(sample_id, "dysplasiaN|DYSN") ~ "DYSN",
    T ~ "Undefined"
  )) %>% 
  mutate(px_id = str_extract(sample_id, "[A-Za-z]{3}")) %>% 
  mutate(group_2 = gsub("[PN]$", "", group)) %>% 
  mutate(group_3 = ifelse(grepl("P$", group), "P", "N")) -> meta.info

## 1.3 Phyloseq object construction

dat %>% dplyr::select(Kingdom:Species) %>% 
  mutate(otu.id = sprintf("otu%03d", 1:n())) %>%
  column_to_rownames("otu.id") %>% as.matrix %>% 
  tax_table -> taxa.tbl

dat %>% dplyr::select(!Kingdom:Species) %>% 
  otu_table(., taxa_are_rows = T) -> otu.tbl

taxa_names(otu.tbl) <- sprintf("otu%03d", 1:nrow(taxa.tbl))

meta.info %>%
  column_to_rownames("sample_id") %>% sample_data -> sample.tbl

ps <- phyloseq(taxa.tbl, sample.tbl, otu.tbl)

## 1.4 Filter and agglomerate taxa

ps.1 <- subset_taxa(ps, !is.na(Phylum))

prevdf <- apply(X = t(otu_table(ps.1)),
                MARGIN = 2,
                FUN = function(x){sum(x > 0)})

prevdf <- data.frame(Prevalence = prevdf,
                     TotalAbundance = taxa_sums(ps.1),
                     tax_table(ps.1))

prevdf1 <- subset(prevdf, Phylum %in% get_taxa_unique(ps.1, "Phylum"))

prevalenceThreshold = 0.05 * nsamples(ps.1)

keepTaxa <- rownames(prevdf1)[(prevdf1$Prevalence >= prevalenceThreshold)]
ps.2 <- prune_taxa(keepTaxa, ps.1)
ps.3 <- tax_glom(ps.2, "Species", NArm = T)
