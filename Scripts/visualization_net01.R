library(igraph)



x1=read.csv('/home/souzounis/R_workplace/NSCLC/Data/Preliminary_miRNA.csv')
links=data.frame('from'=x1$genes,'to'=x1$miRNA )#'label'=x1$regulation

nodes=data.frame('Nodes'=c(x1$genes,x1$miRNA),'Regulation'=c(x1$regulation,rep('miRNA',length(x1$miRNA)) ) )
nodes=nodes[!duplicated(nodes$Nodes),]
net <- graph_from_data_frame(d=links,vertices=nodes,  directed=T)  # vertices=regulation


# colrs=c('#1E88E5','#D81B60','#FFC107','#64598E','#6BAB4F')
# V(net2)[V(net2)$ExpressionPattern=='downregulation']$color='#1E88E5'
# V(net2)[V(net2)$ExpressionPattern=='upregulation']$color='#D81B60'
# V(net2)[V(net2)$Type=='TF']$color='#FFC107'

colrs=c('#1E88E5','#D81B60','#64598E')
V(net)[V(net)$Regulation=='downregulated']$color='#1E88E5'
V(net)[V(net)$Regulation=='upregulated']$color='#D81B60'
V(net)[V(net)$Regulation=='miRNA']$color='#64598E'
#V(net)$size <- V(net)$value*1.5
l <- layout_nicely(net)#,  layout_with_dh(net)
l <- norm_coords(l, ymin=-1, ymax=1, xmin=-1, xmax=1)


export_path='~/R_workplace/NSCLC/Figures/'
tiff(paste0(export_path,'network_net01.tiff'),units = 'in',width =25,height =20, res=300 ) # width =10

node_names <- V(net)$name

idx_01=which(names(V(net))=='CEACAM6' )
idx_02=which(names(V(net))=='hsa-miR-29a-3p' )
idx_03=which(names(V(net))=='MACC1' )
idx_04=which(names(V(net))=='hsa-miR-338-3p' )

specific_nodes1=c(idx_01,idx_02,idx_03,idx_04)
plot(net,
     
     edge.arrow.size=.4, vertex.size=3, 
     vertex.label=node_names, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=2,
     #adjustL = 1.5 ,layout=l*0.9,rescale=F,
     adjustL = 1.5,
     layout=l,rescale=F,
     vertex.frame.color = ifelse(1:length(V(net))  %in% specific_nodes1, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(net))  %in% specific_nodes1, 4, 1),
)

legend(x=1,y=1, c("down-regulated genes","up-regulated genes", "miRNAs"), fill=colrs,#pch=21,
       col="#777777", pt.bg=colrs, pt.cex=3, cex=1, bty="n", ncol=1, text.font = 2)
#x=-1.5, y=-1.1,
#  pt.cex=2, cex=.8,
dev.off()
