
# Using Genome scans programs to detect outliers

## Using Bayescan program

***

### Run Bayescan using command-line
First perform Bayescan program by writing the following command in the terminal:

``
BayeScan2.1_macos64bits <name of your file> -pr_odds 10000 -burn 100000 -n 10000 -all_trace
``

### Go in R environment to visualize results

Remove last features
```{r}
rm(list=ls())
ls()
```

Download libraries
```{r}
library(ggplot2)
```

Download the .g_fst.twt file that contains results from Bayescan
```
bayescan=read.table("file.g_fst.txt")
```

Download the file containing the name of each SNP in the right order
```{r}
SNPb=read.table("snps_bayescan.txt",header=F)
```

Concatenate these two files
```{r}
bayescan=cbind(SNPb, bayescan)
```

Rename the columns
```{r}
colnames(bayescan)=c("SNP","POST_PROB","LOG10_PO","Q_VALUE","ALPHA","FST")
```

Use the information of the Q_value column
```{r}
POST_PROB = 1 & Q_VALUE = 0 == 0.0001 
attach(bayescan)
class(bayescan$Q_VALUE)
bayescan$Q_VALUE <- as.numeric(bayescan$Q_VALUE)
bayescan[bayescan$Q_VALUE<=0.0001,"Q_VALUE"]=0.0001
```

Specify the number of decimals
```{r}
bayescan$POST_PROB <- (round(bayescan$POST_PROB, 4))
bayescan$LOG10_PO <- (round(bayescan$LOG10_PO, 4))
bayescan$Q_VALUE <- (round(bayescan$Q_VALUE, 4))
bayescan$ALPHA <- (round(bayescan$ALPHA, 4))
bayescan$FST <- (round(bayescan$FST, 6))
```

Add a column SELECTION indicating the nature of each SNP : "diversifying", "neutral" or "balancing"
```{r}
bayescan$SELECTION <- ifelse(bayescan$ALPHA>=0&bayescan$Q_VALUE<=0.05,"diversifying",ifelse(bayescan$ALPHA>=0&bayescan$Q_VALUE>0.05,"neutral","balancing"))
bayescan$SELECTION<- factor(bayescan$SELECTION)
levels(bayescan$SELECTION)
```

Create subsets of each category of SNPs
```{r}
positive <- bayescan[bayescan$SELECTION=="diversifying",]
neutral <- bayescan[bayescan$SELECTION=="neutral",]
balancing <- bayescan[bayescan$SELECTION=="balancing",]
xtabs(data=bayescan, ~SELECTION)
```

Save these subsets into a .txt file
```{r}
write.table(neutral, "neutral_snps.txt", row.names=F, quote=F)
write.table(balancing, "balancing_snps.txt", row.names=F, quote=F)
write.table(positive, "positive_snps.txt", row.names=F, quote=F)
```

Transform Log_10Q value for the graph
```{r}
bayescan$LOG10_Q <- log10(bayescan$Q_VALUE)
```

Order the column SELECTION
```{r}
bayescan[["SELECTION"]] <- factor(bayescan[["SELECTION"]],levels=c("diversifying","neutral","balancing"), ordered=T)
levels(bayescan$SELECTION)
```

Observing the number of SNPs of each category
```{r}
xtabs(data=bayescan, ~SELECTION)
```

Use ggplot to visualize results
First, define objects
```{r}
graph_title="Bayescan plot"
x_title="Log10(Q_VALUE)"
y_title="Fst"
posi=length(positive$SELECTION)
neut=length(neutral$SELECTION)
bal=length(balancing$SELECTION)
```

Create a scatter plot with ggplot2
```{r}
graph_1<-ggplot(bayescan,aes(x=LOG10_Q,y=FST))
graph_1+geom_point(aes(colour=bayescan$SELECTION))+
  scale_colour_manual(name="Selection",values=c("black","red","white"))+
  labs(title=graph_title)+
  labs(x=x_title)+
  labs(y=y_title)+
  geom_vline(xintercept=c(log10(0.05)),color="black")+
annotate("text", x= -3, y=0.10,label="32",colour="darkred",size=4)+
annotate("text", x= -1, y=0.05,label="8,324",colour="black",size=4)+
annotate("text", x= -0.15, y=0.03,label="1,800",colour="forestgreen",size=4)+
  theme(axis.title=element_text(size=12, family="Helvetica",face="bold"))
ggsave("bayescan_p1000_lobster.pdf")
dev.off()
```
