

library(readxl)
EV_img_counts <- read_excel("~/R_workplace/NSCLC/Cancers/EV_img_counts.xlsx")

test_kr_1=kruskal.test(EVsCount ~ Status, data = EV_img_counts)
test_wilc_1=pairwise.wilcox.test(EV_img_counts$EVsCount,EV_img_counts$Status,
                     p.adjust.method = "BH")

test_kr_2=kruskal.test(EVsCount ~ Survival, data = EV_img_counts)
test_wilc_2=pairwise.wilcox.test(EV_img_counts$EVsCount,EV_img_counts$Survival,
                                 p.adjust.method = "BH")


library("ggpubr")
p1=ggboxplot(EV_img_counts, x = "Status", y = "EVsCount", 
          color = "Status", palette = c("#00AFBB", "#FC4E07"), # "#FC4E07" #E7B800
          order = c("Non-Relapse", "Relapse"),
          ylab = "Number of EVs") #, xlab = "Group"


p1

p2=ggboxplot(EV_img_counts, x = "Survival", y = "EVsCount", 
             color = "Survival", palette = c("#00AFBB", "#FC4E07"), # "#FC4E07" #E7B800
             order = c("Alive", "Dead"),
             ylab = "Number of EVs") #, xlab = "Group"

p2

library(gridExtra)

export_path='~/R_workplace/NSCLC/Cancers/'
tiff(paste0(export_path,'boxplots_panel_EVs.tiff'),units = 'in',width =7,height =4, res=300 ) # width =10

grid.arrange(p1, p2, nrow = 1)


dev.off()

# Compute the analysis of variance
res.aov_1 <- aov(EVsCount ~ Status, data = EV_img_counts)
# Summary of the analysis
summary(res.aov_1)

TukeyHSD(res.aov_1)

t_test_1=pairwise.t.test(EV_img_counts$EVsCount,EV_img_counts$Status,
                p.adjust.method = "none")

# Compute the analysis of variance
res.aov_2 <- aov(EVsCount ~ Survival, data = EV_img_counts)
# Summary of the analysis
summary(res.aov_2)

TukeyHSD(res.aov_2)

t_test_2=pairwise.t.test(EV_img_counts$EVsCount,EV_img_counts$Survival,
                         p.adjust.method = "none")

