args <- commandArgs(TRUE)
project <- normalizePath(args[1], mustWork = TRUE)
out <- normalizePath(args[2], mustWork = TRUE)
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(grid)

input <- function(f) file.path(project, 'outputs', 'tables', f)
labels <- read_csv(file.path(out, 'labels.csv'), show_col_types = FALSE)
label <- setNames(labels$label, labels$variable)
group_order <- c('white','black','asian','bangladeshi','indian','pakistani','mixed','other_ethnic')
targets <- paste0('share_', group_order)
group <- setNames(c('White','Black','Asian','Bangladeshi','Indian','Pakistani','Mixed','Other ethnic group'), targets)
context <- labels$variable[!labels$variable %in% targets]
panel <- function(x) factor(group[x], levels = unname(group))
save <- function(plot, fig, width, height) {
  ggsave(file.path(out, paste0('figure', fig, '.png')), plot, width = width,
         height = height, dpi = 320, bg = 'white')
}
theme_set(theme_minimal(base_size = 10, base_family = 'Arial'))

corr <- read_csv(input('numeric_correlation_matrix_long.csv'), show_col_types = FALSE) |>
  filter(var1 %in% targets, var2 %in% context) |>
  mutate(group = panel(var1), characteristic = factor(label[var2], levels = rev(label[context])))
stopifnot(nrow(corr) == 248L)
p1 <- ggplot(corr, aes(group, characteristic, fill = correlation)) +
  geom_tile(colour = 'white', linewidth = .25) +
  scale_fill_gradient2(low = '#245794', mid = 'white', high = '#a82a25', limits = c(-1,1), name = 'Pearson r') +
  scale_x_discrete(position = 'top', labels = function(x) ifelse(x == 'Other ethnic group','Other\nethnic group',x)) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = 8, angle = 0, hjust = .5, margin = margin(b = 5)),
        axis.text.y = element_text(size = 8.5), legend.position = 'bottom', plot.margin = margin(12,12,2,8))
save(p1, 1, 6.7, 6.3)
if ('--figure-1-only' %in% args) quit(save = 'no')

read_signs <- function(prefix, name) {
  d <- readRDS(file.path(project, 'outputs', 'models', paste0('mgm_', prefix, '_', name, '.rds')))
  i <- match(name, d$var_names)
  j <- which(d$model$pairwise$wadj[i,] > 0 & d$var_names != 'region')
  data.frame(target = name, neighbour = d$var_names[j], magnitude = d$model$pairwise$wadj[i,j],
             sign = d$model$pairwise$signs[i,j])
}
get_signs <- function(prefix) bind_rows(lapply(targets, function(t) read_signs(prefix, t)))
uk <- get_signs('uk')
baseline <- get_signs('england')
adjusted <- get_signs('spatial_adjusted')
stopifnot(all(bind_rows(uk,baseline,adjusted)$sign %in% c(-1,1)))
write_csv(uk, file.path(out,'signs_uk.csv'))
write_csv(baseline, file.path(out,'signs_england.csv'))
write_csv(adjusted, file.path(out,'signs_adjusted.csv'))

top <- read_csv(input('table_main_top5_target_neighbours_uk.csv'), show_col_types = FALSE) |>
  left_join(uk, by = c('target','neighbour')) |>
  mutate(group = panel(target), characteristic = paste(label[neighbour], as.character(rank), sep = '\n#'),
         characteristic = factor(characteristic, levels = rev(unique(characteristic))),
         signed_label = sprintf('%+.2f', weight * sign), direction = if_else(sign > 0, 'Positive', 'Negative'))
stopifnot(nrow(top) == 40L, all(abs(top$weight - top$magnitude) < 1e-12))
p2 <- ggplot(top, aes(weight, reorder(characteristic, -rank), fill = direction)) +
  geom_col(width = .63) + geom_text(aes(label = signed_label), hjust = -.18, size = 2.9) +
  facet_wrap(~ group, scales = 'free_y', ncol = 2) +
  scale_y_discrete(labels = function(x) sub('\n#.*', '', x)) +
  scale_fill_manual(values = c(Positive = '#12677b', Negative = '#a44724')) +
  scale_x_continuous(limits = c(0,.72), breaks = c(0,.2,.4,.6)) +
  labs(x = 'Absolute regularised association weight', y = NULL, fill = NULL) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 9), strip.text = element_text(face='bold'), legend.position='bottom',
        panel.spacing.x = unit(1.4,'lines'), panel.spacing.y = unit(.65,'lines'))
save(p2, 2, 9.4, 5.7)

classes <- c('High-High','Low-Low','High-Low','Low-High','Not significant')
maps <- bind_rows(lapply(targets, function(t) read_csv(input(paste0('lisa_',t,'.csv')),
                                                       col_select = c(x,y,variable,cluster), show_col_types = FALSE))) |>
  mutate(group = panel(variable), cluster = factor(cluster, levels = classes))
stopifnot(nrow(maps) == 8L * 178605L, !anyNA(maps$cluster))
maps <- maps[order(maps$cluster %in% classes[1:4]), ]
guide_data <- data.frame(x = 170000, xend = 270000, y = 35000, yend = 35000,
                         group = factor('White', levels = unname(group)))
north <- data.frame(x = 630000, xend = 630000, y = 505000, yend = 560000,
                    group = factor('White', levels = unname(group)))
p3 <- ggplot(maps, aes(x,y,colour=cluster)) +
  geom_point(size=.045, alpha=.85, shape=16, stroke=0) +
  geom_segment(data=guide_data, aes(x=x,xend=xend,y=y,yend=yend), inherit.aes=FALSE, linewidth=.55) +
  geom_text(data=guide_data, aes(x=(x+xend)/2,y=y+15000,label='100 km'), inherit.aes=FALSE, size=3) +
  geom_segment(data=north, aes(x=x,xend=xend,y=y,yend=yend), inherit.aes=FALSE,
               arrow=arrow(length=unit(2,'mm'),type='closed'), linewidth=.45) +
  geom_text(data=north,aes(x=x,y=yend+14000,label='N'),inherit.aes=FALSE,size=3) +
  facet_wrap(~group,ncol=4) + coord_equal(xlim=c(65000,680000),ylim=c(0,675000)) +
  scale_colour_manual(values=setNames(c('#a41426','#185f9c','#cf5c24','#3591a3','#c6c6c6'),classes),drop=FALSE) +
  guides(colour=guide_legend(nrow=1, override.aes=list(size=3,alpha=1,shape=15))) +
  labs(colour=NULL) + theme_void(base_size=10,base_family='Arial') +
  theme(strip.text=element_text(face='bold',margin=margin(2,0,2,0)),legend.position='bottom',
        legend.text=element_text(size=8.5), legend.spacing.x=unit(.08,'in'))
save(p3, 3, 9.4, 5.7)

f4 <- read_csv(input('spatial_adjusted_all_group_top5_edge_comparison.csv'), show_col_types=FALSE) |>
  select(target, neighbour, model, abs_weight) |>
  mutate(model = if_else(model == 'Original England MGM', 'Baseline', 'After residualisation')) |>
  pivot_wider(names_from = model, values_from = abs_weight) |>
  group_by(target) |> arrange(desc(Baseline), .by_group=TRUE) |>
  mutate(rank=row_number()) |> ungroup() |>
  mutate(group=panel(target), characteristic=paste(label[neighbour],rank,sep='\n#'))
stopifnot(nrow(f4)==40L, !anyNA(f4$characteristic))
p4 <- ggplot(f4,aes(y=reorder(characteristic,-rank))) +
  geom_segment(aes(x=`After residualisation`,xend=Baseline,yend=reorder(characteristic,-rank)),
               colour='#7b7b7b',linewidth=.45) +
  geom_point(aes(x=Baseline,colour='Baseline',shape='Baseline'),size=2.1) +
  geom_point(aes(x=`After residualisation`,colour='After residualisation',shape='After residualisation'),size=2.1) +
  facet_wrap(~group,scales='free_y',ncol=2) +
  scale_y_discrete(labels=function(x) sub('\n#.*','',x)) +
  scale_x_continuous(limits=c(0,.65),breaks=c(0,.2,.4,.6)) +
  scale_colour_manual(values=c(Baseline='#164e73',`After residualisation`='#ae4a20')) +
  scale_shape_manual(values=c(Baseline=16,`After residualisation`=17)) +
  labs(y=NULL,x='Absolute regularised association weight',colour=NULL,shape=NULL) +
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        axis.text.y=element_text(size=8.5),strip.text=element_text(face='bold'),legend.position='bottom',
        panel.spacing.x=unit(1.15,'lines'),panel.spacing.y=unit(.62,'lines'))
save(p4, 4, 6.7, 7.2)
