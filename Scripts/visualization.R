library(igraph)



x1=read.csv('/home/souzounis/R_workplace/NSCLC/Data/Preliminary_miRNA.csv')
links=data.frame('from'=x1$genes,'to'=x1$miRNA )#'label'=x1$regulation

nodes=data.frame('Nodes'=c(x1$genes,x1$miRNA),'Regulation'=c(x1$regulation,rep('miRNA',length(x1$miRNA)) ) )
nodes=nodes[!duplicated(nodes$Nodes),]
net <- graph_from_data_frame(d=links,vertices=nodes,  directed=T)  # vertices=regulation

colrs=c('green','red','orange')
V(net)[V(net)$Regulation=='downregulated']$color='green'
V(net)[V(net)$Regulation=='upregulated']$color='red'
V(net)[V(net)$Regulation=='miRNA']$color='orange'
#V(net)$size <- V(net)$value*1.5
l <- layout_nicely(net)#,  layout_with_dh(net)
l <- norm_coords(l, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)


export_path='~/R_workplace/NSCLC/Figures/'
tiff(paste0(export_path,'network_01.tiff'),units = 'in',width =16,height =16, res=300 ) # width =10

node_names <- V(net)$name

idx_01=which(names(V(net))=='CEACAM6' )
idx_02=which(names(V(net))=='hsa-miR-29a-3p' )
idx_03=which(names(V(net))=='MACC1' )
idx_04=which(names(V(net))=='hsa-miR-338-3p' )

specific_nodes1=c(idx_01,idx_02,idx_03,idx_04)
plot(net,
     
     edge.arrow.size=.3, vertex.size=7, 
     vertex.label=node_names, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=1,
     adjustL = 1.5 ,layout=l*0.9,rescale=F,
     vertex.frame.color = ifelse(1:length(V(net))  %in% specific_nodes1, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(net))  %in% specific_nodes1, 3, 1),
     )

legend("topright", c("downregulated gene","upregulated gene", "miRNA"), pch=21,
       col="#777777", pt.bg=colrs, pt.cex=3, cex=1, bty="n", ncol=1, text.font = 2)
#x=-1.5, y=-1.1,
#  pt.cex=2, cex=.8,
dev.off()


# working
x2=readxl::read_xlsx('/home/souzounis/R_workplace/NSCLC/Data/Preliminary_lncRNA.xlsx')
links2=data.frame('from'=x2$Regulator,'to'=x2$Target)
links2=links2[-214, ] # remove BRAF, no regulation
nodes2=data.frame('Nodes'= c(x2$Regulator,x2$Target), 'Regulation'=c(rep('regulator',length(x2$Regulator)),x2$ExpressionPattern),'Type'=c(x2$RegulatorType,x2$TargetType))
nodes2=nodes2[!duplicated(nodes2$Nodes),]
nodes2=nodes2[-247,]
net2 <- graph_from_data_frame(d=links2,vertices=nodes2,  directed=T)  # vertices=regulation

colrs=c('green','red','orange')
V(net2)[V(net2)$Regulation=='downregulation']$color='green'
V(net2)[V(net2)$Regulation=='upregulation']$color='red'
V(net2)[V(net2)$Regulation=='regulator']$color='orange'
#V(net)$size <- V(net)$value*1.5
l <- layout_nicely(net2)#,  layout_with_dh(net)
l <- norm_coords(l, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)
# Set node shapes based on 'type' attribute
V(net2)$vertex.shape <- ifelse(V(net2)$Type == 'lncRNA', 'square', 'circle')

node_names <- V(net2)$name

export_path='~/R_workplace/NSCLC/Figures/'
tiff(paste0(export_path,'network_02.tiff'),units = 'in',width =16,height =16, res=300 ) # width =10

plot(net2,
     vertex.shape = V(net2)$vertex.shape,
     edge.arrow.size=.3, vertex.size=6, 
     vertex.label=node_names, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=1,
     adjustL = 1.5 ,layout=l*0.9,rescale=F)

legend("topright", c("downregulated gene","upregulated gene", "regulator"), pch=21,
       col="#777777", pt.bg=colrs, pt.cex=3, cex=1,  bty="n", ncol=1,text.font = 2)

dev.off()

# ------------------------------------------------------------------------------

x2=readxl::read_xlsx('/home/souzounis/R_workplace/NSCLC/Data/Preliminary_lncRNA.xlsx')
links2=data.frame('from'=x2$Regulator,'to'=x2$Target)
links2$RegulationDirection=x2$RegulationDiretion
links2$RegulatoryType=x2$regulatoryType
#links2=links2[-214, ] # remove BRAF, no regulation

#my_types=c(paste0('regulator_',x2$RegulatorType),paste0('target_',x2$TargetType) )
my_types=c(x2$RegulatorType,x2$TargetType )
nodes2=data.frame('Nodes'= c(x2$Regulator,x2$Target), 'NodeType'=c(rep('regulator',length(x2$Regulator)),rep('target',length(x2$Target)) ),'Type'=my_types)
#       The expression pattern refers to the lncRNA (experimentally validated expression pattern)
#       Match the the expression pattern from table x2 to the lncRNAs on nodes2 dt

my_expression=c()
my_nodes=c()
for (i1 in c(1:length(nodes2$Nodes))) {
        tmp_node=nodes2$Nodes[i1]
        my_nodes=c(my_nodes,tmp_node)
        # get the node type
        tmp_type=nodes2$Type[i1]
        # check if it is lncRNA
        y=stringr::str_detect(tmp_type,'lncRNA')
        
        occurance_table=table(my_nodes)
        idx=occurance_table[which(names(occurance_table)==tmp_node)]
        # if it is a lncRNA check its expression
        if(y==TRUE){
                tmp_idx1=which(x2$Regulator==tmp_node)
                tmp_idx2=which(x2$Target==tmp_node)
        if(!rlang::is_empty(tmp_idx1[idx] )){
                my_expression[i1]=x2$ExpressionPattern[tmp_idx1[idx] ]
        }
        
        if(!rlang::is_empty(tmp_idx2)){
                my_expression[i1]=x2$ExpressionPattern[tmp_idx2[idx] ]
        }
        
        }else{
                my_expression[i1]='no_regulation'
   }# close if
} # close for

nodes3=nodes2
nodes3$ExpressionPattern=my_expression
nodes3=na.omit(nodes3)
nodes3=nodes3[!duplicated(nodes3$Nodes),]

# reomoves from likns 2 entries which have NA in Expression Pattern
links2=links2[-c(214,215),]

# check differences between likns and nodes
# f=c(links2$from,links2$to)
# setdiff(f,nodes3$Nodes)

#nodes3=nodes3[-247,]
net2 <- graph_from_data_frame(d=links2,vertices=nodes3,  directed=T)  # vertices=regulation


#colrs=c('green','red','orange','blue','pink')
# paint vertex (node)
colrs=c('#1E88E5','#D81B60','#FFC107','#64598E','#6BAB4F')
V(net2)[V(net2)$ExpressionPattern=='downregulation']$color='#1E88E5'
V(net2)[V(net2)$ExpressionPattern=='upregulation']$color='#D81B60'
V(net2)[V(net2)$Type=='TF']$color='#FFC107'
V(net2)[V(net2)$Type=='miRNA']$color='#64598E'
V(net2)[V(net2)$Type=='PCG']$color='#6BAB4F'


#viridis::magma(n=10)
# paint edges
E(net2)[E(net2)$RegulationDirection=='positively-E']$color="#000004FF"
E(net2)[E(net2)$RegulationDirection=='negatively-E']$color="#56106EFF"
E(net2)[E(net2)$RegulationDirection=='interact']$color="#BB3754FF"
E(net2)[E(net2)$RegulationDirection=='negatively-F']$color="#F98C0AFF"
E(net2)[E(net2)$RegulationDirection=='positively-F']$color="#1E88E5"

#V(net)$size <- V(net)$value*1.5
l <- layout_with_fr(net2)#,  layout_with_dh(net) layout_nicely
l <- norm_coords(l, ymin=-5, ymax=5, xmin=-5, xmax=5)
#l <- norm_coords(l, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)
# Set node shapes based on 'type' attribute
# V(net2)$vertex.shape <- ifelse(V(net2)$Type == 'lncRNA', 'square', 'circle') # init code
V(net2)$vertex.shape <- ifelse(V(net2)$NodeType == 'target', 'square', 
                               ifelse(V(net2)$NodeType == 'regulator', "circle" ,"triangle")) # test code 

E(net2)$lty <- ifelse(E(net2)$RegulatoryType == 'regulation', 1, 
                      ifelse(E(net2)$RegulatoryType == 'association', 3, 6)) # test code

node_names <- V(net2)$name

idx_01=which(names(V(net2))=='MACC1' )
idx_02=which(names(V(net2))=='H19' )
specific_nodes=c(idx_01,idx_02)


export_path='~/R_workplace/NSCLC/Figures/'
tiff(paste0(export_path,'network_test.tiff'),units = 'in',width =16,height =16, res=300 ) # width =10

plot(net2,
     vertex.shape = V(net2)$vertex.shape,
     edge.arrow.size=.3, vertex.size=4, 
     vertex.label=node_names, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=0.1,
     #adjustL = 1 ,layout=l*0.9,rescale=T,
     layout=l,rescale=F,
     vertex.frame.color = ifelse(1:length(V(net2))  %in% specific_nodes, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(net2))  %in% specific_nodes, 3, 1),
     margin = 0.01
     )


legend_labels_1 <- c('target','regulator')
legend_shapes_1 <- c(1,0)  # vertex shapes
legend_colors_1="black"
legend(x=1,y=1, legend = legend_labels_1, pch=legend_shapes_1,
       col=legend_colors_1 ,pt.cex=3, cex=1,  bty="n", y.intersp = 1,ncol=2,text.font = 2)


legend_labels_2 =c("down-regulated lncRNA", "up-pregulated lncRNA", "TF", "miRNA", "PCG")
legend_colors_2=c('#1E88E5','#D81B60','#FFC107','#64598E','#6BAB4F')
#legend_shapes_2 <- 1  

legend(x=1,y=0.75, legend = legend_labels_2,#pch = legend_shapes_2,
       col=legend_colors_2,fill = legend_colors_2, pt.cex=3, cex=1,  bty="n", y.intersp = 1,ncol=2,text.font = 2)


legend_labels_3 <- c("regulation", "binding/interaction","association")
legend_lty_1 <- c(1,3,6)  # vertex shapes
legend_colors_1="black"
legend(x=1,y=0.9, legend = legend_labels_3, lty=legend_lty_1,
       col=legend_colors_1 ,pt.cex=3, cex=1,  bty="n", y.intersp = 1,ncol=2,text.font = 2)



legend_labels_4= c("positively-E","negatively-E","interact","negatively-F","positively-F")

legend_lty_2 <- c(1)  # line types

# Define legend colors
legend_colors_4=c("#000004FF","#56106EFF","#BB3754FF","#F98C0AFF","#1E88E5")
#legend_colors <- c('#1E88E5','#D81B60','#FFC107','#64598E','#6BAB4F')

# Add legend for line types
legend_lty_2=1
#legend("topright", legend = legend_labels, lty = legend_lty, col = "black", bty = "n", y.intersp = 1.5)

legend(x=1,y=0.55, legend = legend_labels_4, lty = legend_lty_2,
       col=legend_colors_4 , pt.cex=3, cex=1,  bty="n", y.intersp = 1,ncol=2,text.font = 2)


dev.off()

# Calculate node centrality (e.g., degree centrality)
centrality <- degree(net2)

# Set a threshold for centrality
threshold <- 1

# Identify nodes with centrality above the threshold
selected_nodes <- which(centrality > threshold)
selected_nodes

# Filter the graph based on selected nodes
subgraph <- induced_subgraph(net2, selected_nodes)

node_names2 <- V(subgraph)$name
l2 <- layout_nicely(subgraph)#,  layout_with_dh(net)
l2 <- norm_coords(l2, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)

idx_01=which(names(V(subgraph))=='MACC1' )
idx_02=which(names(V(subgraph))=='H19' )
specific_nodes=c(idx_01,idx_02)
#specific_nodes=c(24) #18 -thr:2
plot(subgraph,
     vertex.shape = V(subgraph)$vertex.shape,
     edge.arrow.size=.3, vertex.size=6, 
     vertex.label=node_names2, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=1,
     adjustL = 1.5 ,layout=l2*0.9,rescale=F,
     vertex.frame.color = ifelse(1:length(V(subgraph))  %in% specific_nodes, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(subgraph))  %in% specific_nodes, 3, 1),
     )


my_bet <- betweenness(net2)

# Set a threshold for centrality
threshold <- 0

# Identify nodes with centrality above the threshold
selected_nodes2 <- which(my_bet > threshold)
selected_nodes2

# Filter the graph based on selected nodes
subgraph2 <- induced_subgraph(net2, selected_nodes2)

node_names3 <- V(subgraph2)$name
l3 <- layout_nicely(subgraph2)#,  layout_with_dh(net)
l3 <- norm_coords(l3, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)
specific_nodes2=c(18)
plot(subgraph2,
     vertex.shape = V(subgraph2)$vertex.shape,
     edge.arrow.size=.3, vertex.size=6, 
     vertex.label=node_names3, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=1,
     adjustL = 1.5 ,layout=l3*0.9,rescale=F,
     vertex.frame.color = ifelse(1:length(V(subgraph2))  %in% specific_nodes, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(subgraph2))  %in% specific_nodes, 3, 1),
)

my_clos<-closeness(net2)

# Set a threshold for centrality
threshold <- 0.3

# Identify nodes with centrality above the threshold
selected_nodes3 <- which(my_clos > threshold)
selected_nodes3

# Filter the graph based on selected nodes
subgraph3 <- induced_subgraph(net2, selected_nodes3)

node_names4 <- V(subgraph3)$name
l4 <- layout_nicely(subgraph3)#,  layout_with_dh(net)
l4 <- norm_coords(l4, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)
specific_nodes2=c(18)
plot(subgraph3,
     vertex.shape = V(subgraph3)$vertex.shape,
     edge.arrow.size=.3, vertex.size=6, 
     vertex.label=node_names3, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=1,
     adjustL = 1.5 ,layout=l4*0.9,rescale=F,
     vertex.frame.color = ifelse(1:length(V(subgraph2))  %in% specific_nodes, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(subgraph2))  %in% specific_nodes, 3, 1),
)



my_rank<-page_rank(net2)

# Set a threshold for centrality
threshold <- 0.0025

# Identify nodes with centrality above the threshold
selected_nodes4 <- which(my_rank > threshold)
selected_nodes3

# Filter the graph based on selected nodes
subgraph3 <- induced_subgraph(net2, selected_nodes3)

node_names4 <- V(subgraph3)$name
l4 <- layout_nicely(subgraph3)#,  layout_with_dh(net)
l4 <- norm_coords(l4, ymin=-1.1, ymax=1.1, xmin=-1.1, xmax=1.1)
specific_nodes2=c(18)
plot(subgraph3,
     vertex.shape = V(subgraph3)$vertex.shape,
     edge.arrow.size=.3, vertex.size=6, 
     vertex.label=node_names3, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=1,
     adjustL = 1.5 ,layout=l4*0.9,rescale=F,
     vertex.frame.color = ifelse(1:length(V(subgraph2))  %in% specific_nodes, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(subgraph2))  %in% specific_nodes, 3, 1),
)

