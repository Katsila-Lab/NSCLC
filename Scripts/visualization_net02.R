library(igraph)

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
l <- norm_coords(l, ymin=-1, ymax=1, xmin=-1, xmax=1)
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
#tiff(paste0(export_path,'network_test.tiff'),units = 'in',width =40,height =40, res=300 ) # width =10
tiff(paste0(export_path,'network_net02.tiff'),units = 'in',width =40,height =20, res=300 ) # width =10

plot(net2,
     vertex.shape = V(net2)$vertex.shape,
     edge.arrow.size=.4, vertex.size=3, 
     vertex.label=node_names, vertex.label.color='black',#, vertex.color=colrs[V(net)$type]
     vertex.label.dist=.1, vertex.label.font=2, #0.1
     #adjustL = 1 ,layout=l*0.9,rescale=T,
     adjustL = 1.5,
     layout=l,rescale=F,
     vertex.frame.color = ifelse(1:length(V(net2))  %in% specific_nodes, "black", "white"),
     vertex.frame.width = ifelse(1:length(V(net2))  %in% specific_nodes, 3, 1),
     margin = 0.01
)


legend_labels_1 <- c('target','regulator')
legend_shapes_1 <- c(0,1)  # vertex shapes
legend_colors_1="black"
legend(x=1,y=1, legend = legend_labels_1, pch=legend_shapes_1,
       col=legend_colors_1 ,pt.cex=3, cex=1,  bty="n", y.intersp = 1,ncol=2,text.font = 2)


legend_labels_2 =c("down-regulated lncRNAs", "up-regulated lncRNAs", "transcription factors", "miRNAs", "protein-coding genes")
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




# # Create a sample graph
# g <- graph(c(1,2, 2,3, 3,4, 4,5, 5,1, 2,5))
# 
# # Display the graph
# plot(g, edge.label=NA)
# 
# # Filter the graph based on links (edges)
# filtered_edges <- which(E(g)$to == 5)  # Indices of edges where the destination is node 5
# 
# # Create a new graph with the filtered edges
# filtered_graph <- delete_edges(g, filtered_edges)
# 
# # Display the filtered graph
# plot(filtered_graph, edge.label=NA)
