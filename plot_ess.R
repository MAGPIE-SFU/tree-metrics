library(tidyverse)
library(scales)
library(optparse)
library(ggnewscale)

THRESHOLD <- 1e-6

my_ggsave <- function(p, file.name, width = 9, height = 5.33) {
  ggsave(
    plot = p,
    filename = file.name,
    'pdf',
    colormodel = 'rgb',
    useDingbats = FALSE,
    width = width,
    height = height
  )
}

# from https://stackoverflow.com/a/64011534/6490232
`-.gg` <- function(plot, layer) {
  if (missing(layer)) {
    stop("Cannot use `-.gg()` with a single argument. Did you accidentally put - on a new line?")
  }
  if (!is.ggplot(plot)) {
    stop('Need a plot on the left side')
  }
  plot$layers = c(layer, plot$layers)
  plot
}

blank.colour.scale <- scale_colour_manual(
  name = "",
  breaks = character(0),
  limits = character(0),
  values = character(0),
  na.value = 'black',
  guide = 'none'
)

metrics <- c("RF", "WRF", "JRF", "IRF", "MSD", "KF", "PD", "KC", "BHV", "Trip", "Quart", "SPR", "NNIup", "RNNI")
metric.labels <- c("RF", "wRF", "JRF", "IRF", "MS", "KF", "PD", "KC", "BHV", "Trip", "Quart", "SPR", "NNI", "RNNI")

plot_comb_ess <- function(pseudo.ess, approx.ess, frechet.ess, data.labels, filter = NA, ymin = 0, ymax = NA, facet.scales = 'free', ncol = NULL, alt = NULL) {
  if (!is.na(filter)[1]) {
    pseudo.ess <- filter(pseudo.ess, dataset %in% filter) %>% mutate(dataset = factor(dataset, levels = filter))
    approx.ess <- filter(approx.ess, dataset %in% filter) %>% mutate(dataset = factor(dataset, levels = filter))
    frechet.ess <- filter(frechet.ess, dataset %in% filter) %>% mutate(dataset = factor(dataset, levels = filter))
    data.labels <- data.labels[filter]
  }
  
  if (!is.null(alt)) {
    pseudo.ess <- left_join(pseudo.ess, alt, by = "dataset")
    approx.ess <- left_join(approx.ess, alt, by = "dataset")
    frechet.ess <- left_join(frechet.ess, alt, by = "dataset")
    form <- as.formula("data ~ type")
    labs <- 'label_value'
  } else {
    form <- as.formula(". ~ dataset")
    labs <- labeller(dataset = data.labels)
  }
  
  p <- ggplot(
    pseudo.ess,
    aes(x = dist, y = Chain.1)#, colour = dataset)
  ) +
   geom_boxplot(
     aes(color = parity),
     whisker.colour = "black",
     staple.colour = "black",
     box.colour = "black",
     show.legend = FALSE,
     outliers = FALSE,
     alpha = 0
    ) +
    geom_point(
      data = approx.ess,
      aes(x = dist, y = approx.ess, colour = parity),
      shape = 18,
      size = 3,
      show.legend = FALSE
    ) +
    geom_point(
      data = frechet.ess,
      aes(x = dist, y = frechet, colour = parity),
      shape = 4,
      size = 3,
      stroke = 1,
      show.legend = FALSE
    ) +
    geom_text(data = approx.ess, aes(x = dist, label = my.label), y = 100, colour = 'red') +
    facet_wrap(form, scales = facet.scales, labeller = labs, ncol = ncol) +
    ggplot2::labs(x = "Metric", y = "Estimated ESS") +
    scale_x_discrete(
      breaks = metrics,
      limits = metrics,
      labels = metric.labels,
      guide = guide_axis(angle = 45)
    ) +
    scale_colour_manual(breaks = c("small", "median", "high"), limits = c("small", "median", "high"), values = c("#0099FF", "black", "#FF6666")) +
    theme_bw() +
    my.theme
  
  if (!is.na(ymin) || !is.na(ymax)) {
    p + lims(y = c(ymin, ymax))
  } else {
    p
  }
}

options("readr.show_col_types" = FALSE, "readr.show_progress" = FALSE)

prefix <- c(
  alpha="Ireland_alpha", delta="Ireland_delta", hcv="hcv", rsv = 'RSV2',
  alpha_short="Ireland_alpha_short", delta_short="Ireland_delta_short",
  alpha.short="Ireland_alpha.short", delta.short="Ireland_delta.short", hcv.short="hcv.short", rsv.short = 'RSV2.short',
  alpha.low="Ireland_alpha_clean.low", delta.low="Ireland_delta_clean.low", hcv.low="hcv.low", rsv.low = 'RSV2.low',
  alpha.finer="Ireland_alpha_clean.finer", delta.finer="Ireland_delta_clean.finer", hcv.finer="hcv.finer", rsv.finer = 'RSV2.finer',
  `285` = "285", Cratopus = "Cratopus",
  h3n2 = "h3n2_hmc",
  random.1000 = 'random',
  random.copy.1 = 'random_copy_1', random.copy.4 = 'random_copy_4',
  random.copy.vary9 = 'random_copy_vary9', random.copy.vary2 = 'random_copy_vary2', random.copy.vary5 = 'random_copy_vary5',
#  random.walk.1 = 'random_walk_1', random.walk.4 = 'random_walk_4',
 # random.walk.vary9 = 'random_walk_vary9', random.walk.vary2 = 'random_walk_vary2', random.walk.vary5 = 'random_walk_vary5',
#  random.walkbig.1 = 'random_walkbig_1', random.walkbig.4 = 'random_walkbig_4',
#  random.walkbig.vary9 = 'random_walkbig_vary9', random.walkbig.vary2 = 'random_walkbig_vary2', random.walkbig.vary5 = 'random_walkbig_vary5',
#  random.copy.vary = 'random_copy_vary',
  nni.1 = 'nni_1', nni.10 = 'nni_10', nni.100 = 'nni_100', nni.1000 = 'nni_1000', nni.10000 = 'nni_10000',
spr.1 = 'spr_1', spr.10 = 'spr_10', spr.100 = 'spr_100', spr.1000 = 'spr_1000', sor.10000 = 'spr_10000'
#  random.hopfirst.1 = 'random_hopfirst_1', random.hopfirst.vary = 'random_hopfirst_vary',
#  random.hoplast.1 = 'random_hoplast_1', random.hoplast.vary = 'random_hoplast_vary',
#  random.hopmid.1 = 'random_hopmid_1', random.hopmid.vary = 'random_hopmid_vary'
)

theor.ess <- tibble(
  dataset = factor(
    c(
      'random',
      'random_copy_1', 'random_copy_4',
      'random_copy_vary9', 'random_copy_vary2', 'random_copy_vary5',
      'random_walk_1', 'random_walk_4',
      'random_walk_vary9', 'random_walk_vary2', 'random_walk_vary5',
      'random_walkbig_1', 'random_walkbig_4',
      'random_walkbig_vary9', 'random_walkbig_vary2', 'random_walkbig_vary5',
      'random_hopmid_1'
    ),
    levels = c(
      'random',
      'random_copy_1', 'random_copy_4',
      'random_copy_vary9', 'random_copy_vary2', 'random_copy_vary5',
      'random_walk_1', 'random_walk_4',
      'random_walk_vary9', 'random_walk_vary2', 'random_walk_vary5',
      'random_walkbig_1', 'random_walkbig_4',
      'random_walkbig_vary9', 'random_walkbig_vary2', 'random_walkbig_vary5',
      'random_hopmid_1'
    )
  ),
  y = c(1000, 1000, 1000, 909, 667, 556, 1000, 1000, 909, 667, 556, 1000, 1000, 909, 667, 556, NA)
)

#top.limit <- c(rep(NA, 9), 600, 600)
top.limit <- rep(NA, length(prefix))

prefix.t <- tibble(dataset = factor(prefix, levels = prefix)) %>% mutate(id = as.character(1:n()))

args <- OptionParser() %>%
  add_option("--pres", type = 'logical', default = FALSE, action = 'store_true') %>%
  parse_args()

pres <- args$pres

if (pres) {
  my.theme <- theme(
    text = element_text(size = 12)#,
    
#    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 0, lineheight = 100, debug = TRUE)
  )
} else {
  my.theme <- theme()#axis.text.x = element_text(angle = 45, hjust = .75))
}

if (pres) {
  data.name <- c(
    "Alpha", "Delta", "HCV", "RSV",
    "Alpha", "Delta",
    "Alpha", "Delta", "HCV", "RSV",
    "Alpha", "Delta", "HCV", "RSV",
    "Alpha", "Delta", "HCV", "RSV",
    "Weevil (MrBayes)", "Weevil (BEAST)",
    "Influenza",
    "Random trees",
    "Random trees (2 copies)", "Random trees (5 copies)",
    "Random trees (Poisson p=0.9 copies)", "Random trees (Poisson p=0.5 copies)", "Random trees (Poisson p=0.2 copies)",
    # "Toy_walk-1", "Toy-walk-4",
    # "Toy-walkvary-0.9", "Toy-walkvary-0.5", "Toy-walkvary-0.2",
    # "Toy_walkbig1", "Toy-walkbig4",
    # "Toy-walkbigvary9", "Toy-walkbigvary2", "Toy-walkbigvary5",
    #  "Toy-copyvary",
    "1 NNI step", "10 NNI steps", "100 NNI steps", "1000 NNI steps", "Random-NNI-10000",
    "1 SPR step", "10 SPR steps", "100 SPR steps", "1000 SPR steps", "Random-SPR-10000"
    #  "Toy-hopfirst", "Toy-hopfirstvary",
    #  "Toy-hoplast", "Toy-hoplastvary",
    #  "Toy-hopmid", "Toy-hopmidvary"
  ) %>%
    setNames(prefix)
} else {
  data.name <- c(
    "Alpha", "Delta", "HCV", "RSV",
    "Alpha", "Delta",
    "Alpha", "Delta", "HCV", "RSV",
    "Alpha", "Delta", "HCV", "RSV",
    "Alpha", "Delta", "HCV", "RSV",
    "Weevil (MrBayes)", "Weevil (BEAST)",
    "Influenza",
    "Toy",
    "Toy-copy-2", "Toy-copy-5",
    "Toy-copyvary-0.9", "Toy-copyvary-0.5", "Toy-copyvary-0.2",
    # "Toy_walk-1", "Toy-walk-4",
    # "Toy-walkvary-0.9", "Toy-walkvary-0.5", "Toy-walkvary-0.2",
    # "Toy_walkbig1", "Toy-walkbig4",
    # "Toy-walkbigvary9", "Toy-walkbigvary2", "Toy-walkbigvary5",
    #  "Toy-copyvary",
    "Random-NNI-1", "Random-NNI-10", "Random-NNI-100", "Random-NNI-1000", "Random-NNI-10000",
    "Random-SPR-1", "Random-SPR-10", "Random-SPR-100", "Random-SPR-1000", "Random-SPR-10000"
    #  "Toy-hopfirst", "Toy-hopfirstvary",
    #  "Toy-hoplast", "Toy-hoplastvary",
    #  "Toy-hopmid", "Toy-hopmidvary"
  ) %>%
  setNames(prefix)
}

pseudo.ess <- paste0("stats/", prefix, ".psuedoess.csv") %>%
  lapply(read_csv) %>%
  bind_rows(.id = 'id') %>%
  right_join(prefix.t, ., by = "id") %>%
  select(-id) %>%
  filter(dist %in% metrics)

pseudo.median.ess <- pseudo.ess %>%
  group_by(dataset, dist) %>%
  summarize(pseudo = median(Chain.1)) %>%
  ungroup() %>%
  group_by(dataset) %>%
  mutate(small = pseudo < median(pseudo) - THRESHOLD, high = pseudo > median(pseudo) + THRESHOLD) %>%
  mutate(parity = ifelse(small, "small", ifelse(high, "high", "median"))) %>%
  ungroup()

pseudo.ess <- left_join(
  pseudo.ess, select(pseudo.median.ess, dataset, dist, parity),
  by = c(dataset = "dataset", dist = "dist")
)

frechet.ess <- paste0("stats/", prefix, ".frechetess.csv") %>%
  lapply(read_csv) %>%
  bind_rows(.id = 'id') %>%
  right_join(prefix.t, ., by = "id") %>%
  select(-id) %>%
  filter(dist %in% metrics) %>%
  group_by(dataset) %>%
  mutate(small = frechet < median(frechet) - THRESHOLD,  high = frechet > median(frechet) + THRESHOLD) %>%
  mutate(parity = ifelse(small, "small", ifelse(high, "high", "median"))) %>%
  ungroup()

approx.ess <- paste0("stats/", prefix, ".approxess.csv") %>%
  lapply(read_csv) %>%
  bind_rows(.id = 'id') %>%
  right_join(prefix.t, ., by = "id") %>%
  select(-id) %>%
  filter(dist %in% metrics) %>%
  group_by(dataset) %>%
  mutate(small = approx.ess < median(approx.ess) - THRESHOLD,  high = approx.ess > median(approx.ess) + THRESHOLD) %>%
  mutate(parity = ifelse(small, "small", ifelse(high, "high", "median"))) %>%
  ungroup() %>%
  mutate(
    my.label = ifelse(
      dist != "IRF" | ! dataset %in% c("random_copy_4", "random_copy_vary5", "spr_1", "nni_10", "nni_100"),
      NA,
      as.character(round(approx.ess, 0))
    ),
    approx.ess = ifelse(
      dist != "IRF" | ! dataset %in% c("random_copy_4", "random_copy_vary5", "spr_1", "nni_10", "nni_100"),
      approx.ess,
      NA
    )
  )

#ess.comb.p <-plot_comb_ess(pseudo.ess, approx.ess, frechet.ess, data.labels = data.name)

ess.comb.weevil.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = c("285", "Cratopus", "h3n2_hmc")
) -
  geom_hline(
  aes(yintercept = y),
  data = tibble(y = c(7502, 2501, 2701), dataset = c("285", "Cratopus", "h3n2_hmc")),
  linetype = 'dashed',
  colour = 'gray',
  linewidth = 1
)

comb.all.filt <- c("Ireland_alpha_short", "Ireland_delta_short", "hcv.short", "RSV2.short", "Ireland_alpha_clean.low", "Ireland_delta_clean.low", "hcv.low", "RSV2.low", "Ireland_alpha", "Ireland_delta", "hcv", "RSV2")
comb.alt <- tibble(
  dataset = comb.all.filt,
  data = rep(c("Alpha", "Delta", "HCV", "RSV"), 3),
  type =factor(c(rep("Short", 4), rep("Middle", 4), rep("Long", 4)), levels = c("Short", "Middle", "Long")),
  y = c(4501, 4501, 901, 1801, 2000, 2000, 2000, 2000, 1801, 1801, 1801, 1801)
)

ess.comb.emp.all.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = comb.all.filt,
  alt = comb.alt,
  ncol = 3
) -
  geom_hline(
    aes(yintercept = y),
    data = comb.alt,
    linetype = 'dashed',
    colour = 'gray',
    linewidth = 1
  )

ess.comb.emp.low.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = c("Ireland_alpha_clean.low", "Ireland_delta_clean.low", "hcv.low", "RSV2.low")
) -
  geom_hline(
    aes(yintercept = y),
    data = tibble(
      y = c(2000, 2000, 2000, 2000),
      dataset = factor(c("Ireland_alpha_clean.low", "Ireland_delta_clean.low", "hcv.low", "RSV2.low"))
    ),
    linetype = 'dashed',
    colour = 'gray',
    linewidth = 1
  )

ess.comb.emp.finer.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = c("Ireland_alpha_clean.finer", "Ireland_delta_clean.finer", "hcv.finer", "RSV2.finer")
) -
  geom_hline(
    aes(yintercept = y),
    data = tibble(
      y = c(18002, 18002, 18002, 18002),
      dataset = factor(c("Ireland_alpha_clean.finer", "Ireland_delta_clean.finer", "hcv.finer", "RSV2.finer"))
    ),
    linetype = 'dashed',
    colour = 'gray',
    linewidth = 1
  )

ess.comb.emp.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = c("Ireland_alpha", "Ireland_delta", "hcv", "RSV2") #, "285")
) -
#  scale_colour_manual(
#    name = "",
#    breaks = c("Ireland_alpha", "Ireland_delta", "hcv", "RSV2"),
#    limits = c("Ireland_alpha", "Ireland_delta", "hcv", "RSV2"),
#    labels = c("Alpha", "Delta", "HCV", "RSV"),
#    values = c("#E41A1C", "#7570B3", "#1B9E77", "#1F78B4"),
#    guide = 'none'
#  ) +
  geom_hline(
    aes(yintercept = y),
    data = tibble(
        y = c(1801, 1801, 1801, 1801),
        dataset = factor(c("Ireland_alpha", "Ireland_delta", "hcv", "RSV2"))
      ), #, 30004) //, "285"))), #c(4501, 4501, 901, 1801)
    linetype = 'dashed',
    colour = 'gray',
    linewidth = 1
  )

ess.comb.emp.short.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = c("Ireland_alpha.short", "Ireland_delta.short", "hcv.short", "RSV2.short") #, "285")
) -
  #  scale_colour_manual(
  #    name = "",
  #    breaks = c("Ireland_alpha", "Ireland_delta", "hcv", "RSV2"),
  #    limits = c("Ireland_alpha", "Ireland_delta", "hcv", "RSV2"),
  #    labels = c("Alpha", "Delta", "HCV", "RSV"),
  #    values = c("#E41A1C", "#7570B3", "#1B9E77", "#1F78B4"),
  #    guide = 'none'
  #  ) +
  geom_hline(
    aes(yintercept = y),
    data = tibble(
      y = c(4501, 4501, 901, 1801),
      dataset = factor(c("Ireland_alpha.short", "Ireland_delta.short", "hcv.short", "RSV2.short"))
    ), #, 30004) //, "285"))), #c(4501, 4501, 901, 1801)
    linetype = 'dashed',
    colour = 'gray',
    linewidth = 1
  )

toy.filter <- c(
  'random',
  'random_copy_1', 'random_copy_4',
  'random_copy_vary9', 'random_copy_vary2', 'random_copy_vary5'
  #   'random_walk_1', 'random_walk_4',
  #   'random_walk_vary9', 'random_walk_vary2', 'random_walk_vary5',
#  'random_walkbig_1', 'random_walkbig_4',
#  'random_walkbig_vary9', 'random_walkbig_vary2', 'random_walkbig_vary5'
  #    'random_hopmid_1'
)

ess.comb.toy.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter = toy.filter,
  facet.scales = 'fixed'
) +
  blank.colour.scale -
  geom_hline(
    aes(yintercept = y),
    data = filter(theor.ess, dataset %in% toy.filter),
    linetype = 'solid',
    colour = 'gray',
    linewidth = 2,
  )

ess.comb.nni.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter =  if (pres)  {
    c('nni_1', 'nni_10', 'nni_100', 'nni_1000')
  } else {
    c('nni_1', 'nni_10', 'nni_100', 'nni_1000', 'nni_10000')
  },
  facet.scales = 'free',
  ncol = ifelse(pres, 1, 3),
  ymin = NA
) #+
#  blank.colour.scale

ess.comb.spr.p <- plot_comb_ess(
  pseudo.ess,
  approx.ess,
  frechet.ess,
  data.labels = data.name,
  filter =  if (pres)  {
      c('spr_1', 'spr_10', 'spr_100', 'spr_1000')
    } else {
      c('spr_1', 'spr_10', 'spr_100', 'spr_1000', 'spr_10000')
    },
  facet.scales = 'free',
  ncol = ifelse(pres, 1, 3),
  ymin = NA
)# +
# blank.colour.scale 

# Summary "Table"
ess.sum.emp <- full_join(
  pseudo.median.ess,
  frechet.ess,
  by = c("dataset", "dist"),
  suffix = c(".pseudo", ".frechet")
) %>%
  full_join(
    approx.ess,
    by = c("dataset", "dist")
  ) %>%
  mutate(small.approx = small, high.approx = high) %>%
  select(-small) %>%
  select(-high) %>%
  filter(dataset %in% c("Ireland_alpha_clean.low", "Ireland_delta_clean.low", "hcv.low", "RSV2.low", "285", "Cratopus", "h3n2_hmc")) %>%
  pivot_longer(
    cols = c("small.pseudo", "small.frechet", "small.approx"),
    names_to = "method",
    values_to = "small",
    names_prefix = "small."
  ) %>%
  mutate(high = ifelse(method == "pseudo", high.pseudo, ifelse(method == "frechet", high.frechet, high.approx))) %>%
  select(dataset, dist, method, small, high) %>%
  group_by(method, dist) %>%
  summarize(small = sum(small), high = sum(high)) %>%
  mutate(eq = 7 - small - high) %>%
  mutate(x = as.integer(factor(method, levels = c("approx", "pseudo", "frechet"))))
 # summarize(high = 7 - sum(small))

ess.sum.emp.p <- ggplot(ess.sum.emp, aes(y = dist)) +
  geom_tile(aes(x = x - .3, fill = small), width = 0.3) +
  #  geom_text(aes(label = high)) +
  scale_fill_gradient(
    name = "Lower",
    limits = c(0, 7),
    low = "white", 
    high = "blue"
  ) +
  new_scale("fill") +
  geom_tile(aes(x = x, fill = eq), width = 0.3) +
  #  geom_text(aes(label = high)) +
  scale_fill_gradient(
    name = "Equal",
    limits = c(0, 7),
    low = "white", 
    high = "black"
  ) +
  new_scale("fill") +
  geom_tile(aes(x = x + 0.3, fill = high), width = 0.3) +
#  geom_text(aes(label = high)) +
  scale_fill_gradient(
    name = "Higher",
    limits = c(0, 7),
    low = "white", 
    high = "red"
  ) +
  scale_y_discrete(
    name = "Metric",
    breaks = rev(metrics),
    limits = rev(metrics),
    labels = rev(metric.labels)
  ) +
  scale_x_continuous(
    name = "Method",
    breaks = c(1, 2, 3),
#    limits = c("approx", "pseudo", "frechet"),
    labels = c("approximate ESS", "pseudo ESS", "Frechet correlation ESS")
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

postfix = ifelse(pres, "_pres", "")

my_ggsave(ess.comb.weevil.p, paste0("plots/ess_comb_weevil", postfix, ".pdf"), width = 9, height = 3)
my_ggsave(ess.comb.emp.all.p, paste0("plots/ess_comb_emp_all", postfix, ".pdf"), width = 9, height = 12)
#my_ggsave(ess.comb.emp.p, paste0("plots/ess_comb_emp", postfix, ".pdf"), width = 6)
#my_ggsave(ess.comb.emp.short.p, paste0("plots/ess_comb_emp_short", postfix, ".pdf"), width = 6)
#my_ggsave(ess.comb.emp.low.p, paste0("plots/ess_comb_emp_low", postfix, ".pdf"), width = 6)
#my_ggsave(ess.comb.emp.finer.p, paste0("plots/ess_comb_emp_finer", postfix, ".pdf"), width = 6)
my_ggsave(ess.comb.toy.p, paste0("plots/ess_comb_toy", postfix, ".pdf"))
my_ggsave(ess.comb.nni.p, paste0("plots/ess_comb_nni", postfix, ".pdf"), width = ifelse(pres, 3, 9), height = ifelse(pres, 10.66, 5.33))
my_ggsave(ess.comb.spr.p, paste0("plots/ess_comb_spr", postfix, ".pdf"), width = ifelse(pres, 3, 9), height = ifelse(pres, 10.66, 5.33))
my_ggsave(ess.sum.emp.p, paste0("plots/ess_sum_emp", postfix, ".pdf"), width = 6, height = 6)