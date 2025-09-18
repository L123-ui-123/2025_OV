
set.seed(1234)
unicox<-tumor_surv_exp
outTab=data.frame()
for(i in colnames(unicox[ , 4:ncol(unicox)])){
  cox <- coxph(Surv(time, status) ~ unicox[ , i], data = unicox)
  coxSummary = summary(cox)
  outTab = rbind(outTab, cbind(gene = i, HR = coxSummary$coefficients[ , "exp(coef)"],
                               HR.95L = coxSummary$conf.int[ , "lower .95"],
                               HR.95H = coxSummary$conf.int[ , "upper .95"],
                               z = coxSummary$coefficients[ , "z"],
                               pvalue = coxSummary$coefficients[ , "Pr(>|z|)"]))
}

outTab<-na.omit(outTab)
write.table(outTab, file = "univariateCox_prognosis.xls", sep = "\t", row.names = F,
            quote = F)
write.table(outTab[outTab$pvalue < 0.05, ], file = "univariateCox_P0.05_prognosis.xls",
            sep = "\t", row.names = F, quote = F)
write.table(outTab[outTab$pvalue < 0.01, ], file = "univariateCox_P0.01_prognosis.xls",
            sep = "\t", row.names = F, quote = F)


rt<-read.table("univariateCox_P0.05_prognosis.xls",header=T,sep="\t",row.names=1,check.names=F)
gene <- rownames(rt)


# NMF 

library(NMF)
library(ggsci)
library(survival)
library(ggplot2)
library(ggpubr)
library(magrittr)
library(survminer)
library(TSHRC)

rt<-tumor_surv_exp
filter <- rt[gene, ]
unique(filter$id == gene)  #check
ranks <- 2:10
estim <- lapply(ranks, function(r){
  fit <- nmf(filter, r, nrun = 5, seed = 1234, method = "brunet") 
  list(fit = fit, consensus = consensus(fit), .opt = "vp",coph = cophcor(fit))
})
# method:lee,brunet

names(estim) <- paste('rank', ranks)
sapply(estim, '[[', 'coph')
pdf("cophenetic.pdf")
par(cex.axis=1.5)
plot(ranks, sapply(estim, '[[', 'coph'),
     xlab="", ylab="", type="b",
     col="red", lwd=4,xaxt="n")
axis(side = 1, at=1:10)
title(xlab="number of clusters", ylab="Cophenetic coefficient", cex.lab=1.5)
dev.off()

rank <- 2  #select cluster number
seed <- 1234
rownames(filter) <- gsub("Signature","Sig",rownames(filter))  #????????
mut.nmf <- nmf(filter,
               rank = rank,
               seed = seed,
               method = "brunet")
index <- extractFeatures(mut.nmf,"max")
sig.order <- na.omit(unlist(index))

filter2 <- filter[sig.order,]
mut.nmf2 <- nmf(filter2,
                rank = rank,
                seed = seed,
                method = "brunet")
cluster <- predict(mut.nmf2) # ????????
write.table(cluster,file="cluster_2.txt",sep="\t",quote=F,col.names=F)


cluster<-read.table("cluster_2.txt",header = F)
table(cluster$V2)
colnames(cluster)<-c("Sample","Cluster")
cluster$Cluster<-gsub("1","Cluster1",cluster$Cluster)
cluster$Cluster<-gsub("2","Cluster2",cluster$Cluster)

# survival
colnames(cluster)<-c("Sample","Cluster")
surv_tumor<-tumor_surv_exp[,c(1:3)]
surv_tumor$sample<-gsub("-",".",surv_tumor$sample)
surv_tumor<-merge(surv_tumor,cluster,by.x="sample",by.y="Sample")
rownames(surv_tumor) <- surv_tumor$sample

rt = surv_tumor
diff = survdiff(Surv(time, status) ~ Cluster, data = rt)
pValue = 1 - pchisq(diff$chisq, df = 1)
pValue = signif(pValue, 4)
pValue
fit <- survfit(Surv(time, status) ~ Cluster, data = rt)
#summary(fit)  #See five-year survival rates
ggsurvplot(fit, 
           data = rt,  
           conf.int = F, 
           pval = TRUE,  ）


# DEG 
library(limma)
cluster<- read.table("cluster_2.txt") 
cluster1num<-table(df$Cluster)[[1]] 
cluster2num<-table(df$Cluster)[[2]]
cat(cluster1num,cluster2num)
list <- c(rep("Cluster1", cluster1num),rep("Cluster2",cluster2num)) %>% factor(., levels = c("Cluster1", "Cluster2"), ordered = F)
list <- model.matrix(~factor(list)+0)  
colnames(list) <- c("Cluster1", "Cluster2")
df.fit <- lmFit(df, list) 
df.matrix <- makeContrasts(Cluster1 - Cluster2 , levels = list)
fit <- contrasts.fit(df.fit, df.matrix)
fit <- eBayes(fit)
tempOutput <- topTable(fit,n = Inf, adjust = "fdr")
foldChange = 0.585
padj = 0.05
All_diffSig <- tempOutput[(tempOutput$adj.P.Val < padj & (tempOutput$logFC>foldChange | tempOutput$logFC < (-foldChange))),]
All_diffSig$group[All_diffSig$logFC > foldChange] <-  "Up"
All_diffSig$group[All_diffSig$logFC < -foldChange] <- "Down"
write.csv(tempOutput,"cluster_DE_ALL_nmf_limma.csv",row.names = T,quote=F)
write.csv(All_diffSig,"cluster_DE_nmf_limma.csv",row.names = T,quote=F)



######model
  unicox<-train
  outTab=data.frame()
  for(i in colnames(unicox[ , 4:ncol(unicox)])){
    cox <- coxph(Surv(time, status) ~ unicox[ , i], data = unicox)
    coxSummary = summary(cox)
    outTab = rbind(outTab, cbind(gene = i, HR = coxSummary$coefficients[ , "exp(coef)"],
                                 HR.95L = coxSummary$conf.int[ , "lower .95"],
                                 HR.95H = coxSummary$conf.int[ , "upper .95"],
                                 z = coxSummary$coefficients[ , "z"],
                                 pvalue = coxSummary$coefficients[ , "Pr(>|z|)"]))
  }
  
  outTab<-na.omit(outTab)
  write.table(outTab, file = "univariateCox_model.xls", sep = "\t", row.names = F,
              quote = F)
  write.table(outTab[outTab$pvalue < 0.05, ], file = "univariateCox_cluster_DE_model_P0.05.xls",
              sep = "\t", row.names = F, quote = F)
  write.table(outTab[outTab$pvalue < 0.01, ], file = "univariateCox_cluster_DE_model_P0.01.xls",
              sep = "\t", row.names = F, quote = F)

  gene <- outTab[outTab$pvalue < 0.05, ]$gene

  rt<-unicox[,which(colnames(unicox) %in% c("sample","time","status",gene))]
  x = as.matrix(rt[ , c(4:ncol(rt))])
  y = data.matrix(Surv(rt$time, rt$status))
  fit <- glmnet(x, y, family = "cox", alpha = 1)
  cvfit <- cv.glmnet(x, y, family = "cox", alpha = 1, nfolds=10)
  coef <- coef(fit, s = cvfit$lambda.min)
  index <- which(coef != 0)
  actCoef <- coef[index]
  lassoGene = row.names(coef)[index]
  geneCoef = cbind(Gene = lassoGene, Coef = actCoef)
  write.table(geneCoef, file = "geneCoef.txt", sep = "\t", quote = F, row.names = F)
  cols = match(geneCoef[ , 1], colnames(rt))
  rt1 = rt[ , c(2, 3, cols)]
 
 # train
  cox <- coxph(Surv(time, status) ~ ., data = rt1)
  cox = step(cox, direction = "both", steps = 5000)
  riskScore = predict(cox, type = "risk", newdata = rt1)
  Risk = as.vector(ifelse(riskScore > median(riskScore), "High", "Low"))
  write.table(cbind(id = rownames(rt), cbind(rt1[ , 1:2], riskScore, Risk)),
              file = "Train_risk.txt", sep = "\t", quote = F, row.names = F)
  risk_train<-cbind(id = rownames(rt), cbind(rt1[ , 1:2], riskScore, Risk))
  rt<-risk_train
  ROC_rt <- timeROC(T = rt$time, delta = rt$status, marker = rt$riskScore,
                    cause = 1, weighting = 'aalen', times = c(1, 3, 5),
                    ROC = TRUE, iid = FALSE)
  

  #test
  rt<-test
  riskScore = predict(cox, type = "risk", newdata = rt1)
  Risk = as.vector(ifelse(riskScore > median(riskScore), "High", "Low"))
  write.table(cbind(id = rt[ , 1], cbind(rt1[ , 1:2], riskScore, Risk)),
              file = "Test_risk.txt", sep = "\t", quote = F, row.names = F)
  risk_test<-cbind(id = rt[ , 1], cbind(rt1[ , 1:2], riskScore, Risk))
  rt<-risk_test
  ROC_rt <- timeROC(T = rt$time, delta = rt$status, marker = rt$riskScore,
                    cause = 1, weighting = 'aalen', times = c(1, 3, 5),
                    ROC = TRUE, iid = FALSE)
 



# immune

library(IOBR)
library(GSVA)
library(GSEABase)
library(reshape2)
library(pheatmap)
library(ggplot2)
library(cowplot)
library(ggpubr)



data <- 2^data-1
eset <- as.data.frame(t(data))
eset<-as.matrix(eset)
gmtFile="immune.gmt"  
geneSet=getGmt(gmtFile, geneIdType = SymbolIdentifier())
gsvaP<-ssgseaParam(exprData = eset,geneSets = geneSet) #eset <- as.matrix(eset)  ,需要matrix
ssgseaScore=gsva(gsvaP)
normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
ssgseaOut = normalize(ssgseaScore)
ssgseaOut = rbind(id=colnames(ssgseaOut),ssgseaOut)
write.table(ssgseaOut, file = "ssgseaOut.txt", sep = "\t", quote = F, col.names = F)


estimate<-deconvo_tme(eset = eset, method = "estimate")
write.csv(estimate,"estimate.csv",row.names = F,quote = F)
cibersort<-deconvo_tme(eset = eset, method = "cibersort", arrays = FALSE, perm = 200 )
write.csv(cibersort,"cibersort.csv",row.names = F,quote = F)
timer<-deconvo_tme(eset = eset, method = "timer", group_list = rep("stad",dim(eset)[2]))
write.csv(timer,"timer.csv",row.names = F,quote = F)
xcell<-deconvo_tme(eset = eset, method = "xcell")  #error
write.csv(xcell,"xcell.csv",row.names = F,quote = F)
mcp<-deconvo_tme(eset = eset, method = "mcpcounter")
write.csv(mcp,"mcp.csv",row.names = F,quote = F)
epic <- deconvo_tme(eset = eset, method = "epic", arrays = TRUE)
write.csv(epic,"epic.csv",row.names = F,quote = F)
ips <- deconvo_tme(eset = eset, method = "ips", plot= F)
write.csv(ips,"ips.csv",row.names = F,quote = F)
im_quantiseq <- deconvo_tme(eset = eset,method = "quantiseq",scale_mrna = T)
write.csv(ips,"quantiseq.csv",row.names = F,quote = F)

p<-ggplot(estimate, aes(x = cluster, y = TumorPurity_estimate, fill = 	cluster)) +
  geom_rain(rain.side = 'l',alpha = .5)+
  scale_color_manual(values=rev(mycolor)) + 
  scale_fill_manual(values=rev(mycolor)) + 
  theme_bw()+
  theme(panel.grid.major=element_line(colour=NA),
        panel.background = element_rect(fill = "transparent",colour = NA),
        plot.background = element_rect(fill = "transparent",colour = NA),
        panel.grid.minor = element_blank())+
  ggtitle("Tumor Purity")+
  stat_compare_means(
    method = "wilcox.test",label = "p.signif", #t.test  wilcox.test   anova  kruskal.test
    label.x = 1.4)+
  labs(x = "", y = "Score") +
  theme(axis.text.x = element_text(size=13),)



tcia <- read_tsv("TCIA-ClinicalData.tsv", col_names = TRUE)
tcia$barcode<-gsub("-",".",tcia$barcode)
rt1<-merge(risk,tcia,by.x="id",by.y="barcode")


p <- ggviolin(rt1, x = "cluster", y = "ips_ctla4_neg_pd1_pos", fill = "cluster",
              palette = c( "#E64B35FF","#0072B5FF"), add = "boxplot",
              add.params = list(fill="white"))+
  ylab("ips_ctla4_neg_pd1_pos")+
  stat_compare_means(label.x = 1.5, label = "p.signif",size=5)+
  theme(text = element_text(size = 13))



# estimate plot，
estimate <- read.csv("estimate.csv",header = T)
mycolor<-c("#004097","darkred")
for (i in 3:6) {
  plot <- colnames(estimate)[i]
  print(plot)
  plottitle <- strsplit(plot, "_")[[1]][1]
p <- ggplot(estimate, aes(x = cluster, y = .data[[plot]], fill = 	cluster)) +
  geom_rain(rain.side = 'l',alpha = .5)+
  scale_color_manual(values=rev(mycolor)) + 
  scale_fill_manual(values=rev(mycolor)) + 
  theme_bw()+
  theme(panel.grid.major=element_line(colour=NA),
        panel.background = element_rect(fill = "transparent",colour = NA),
        plot.background = element_rect(fill = "transparent",colour = NA),
        panel.grid.minor = element_blank())+
  ggtitle(plottitle)+
  stat_compare_means(
    method = "wilcox.test",label = "p.signif", 
    label.x = 1.4)+
  labs(x = "", y = "Score") +
  theme(
    axis.text.x = element_text(size=13),
  )

ggsave(paste0("estimate_",plot,".pdf"),plot = p,width = 4,height = 4)
ggsave(paste0("estimate_",plot,".tiff"),plot = p,width = 4,height = 4,dpi = 400,units = "in",bg = "white")
}

cibersort <- read.csv("/cibersort.csv")
ciber<-cibersort[,-c(24:26)]
ciber<-melt(ciber,id.vars=c("ID"))

p1 <- ciber %>% 
  ggplot(aes(x=ID,y=Fraction))+
  geom_bar(stat = "identity",position = "stack",aes(fill=Cell_Type))+
  labs(x=NULL)+
  facet_grid(~Group,scales= "free",space= "free")+
  scale_y_continuous(expand = c(0,0))+
  scale_fill_manual(values = x ,name=NULL)+ # iobr还给大家准备了几个色盘，贴心！
  theme_bw()+
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "bottom"
  )
p1


ggsave(filename = "ciber.pdf",plot = p1,height = 10,width = 12,dpi = 600,)

ssgsea<-t(ssgseaOut)
box_ssgsea<-merge(a,risk,by="id")
box_ssgsea<-box_ssgsea[order(box_ssgsea[,4]),]

p2 <- ggboxplot(box_ssgsea, x = "Cell_composition", y = "Score", 
                fill  = "Group",
                palette = c("#E64B35FF","#0072B5FF"),
                outlier.shape = NA,
                bxp.errorbar = T,
) +
  # ylim(0,0.02)+
  stat_compare_means(aes(group = Group),method = "wilcox.test",label = "p.signif") +
  labs(x = "", y = "Score", color = "") +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
  )
p2

ggsave(filename = "ssgsea_boxplot.pdf",plot = p2,width = 12,height = 6)

# immune check point
imm_checkp = read.table("check_point_gene.txt",sep="\t",header=F,check.names=F) 
rows = na.omit(match(imm_checkp$V1, rownames(rt)))
rt_imm_checkp = rt[rows, ]
write.table(rt_imm_checkp, file="Immune_checkpoint_exp.txt", sep="\t",
            quote=F, col.names=T, row.names=T)
rt=read.table("../05.immune/Immune_checkpoint_exp.txt",sep="\t",header=T,row.names=1,
              check.names=F)    

data = data.frame()
rows = na.omit(match(rownames(rt), rownames(Type)))
for(i in colnames(rt)){
  a = as.data.frame(cbind(expression=rt[ , i], gene=i, Subtype=as.vector(Type[rows, 2])))
  a[ , 1] = as.numeric(a[ , 1])
  test <- wilcox.test(expression ~ Subtype, data = a)
  pValue = test$p.value
  if(!is.na(pValue) & pValue < 0.01){
    data = rbind(data, a)
    print(pValue)
  }

}
write.table(data, file="data.txt",sep="\t",row.names=F,quote=F)

data=read.table("data.txt",sep="\t",header=T,check.names=F)  

data$Risk = factor(data$Subtype, levels = c("cluster1", "cluster2"))
p = ggboxplot(data, x="gene", y="expression", fill = "Risk",
              ylab = "Gene expression",
              xlab = "", palette = c("#a60321","#0072B5FF"))+
  theme(text = element_text(size = 13))
p = p+rotate_x_text(60)
p = p+stat_compare_means(aes(group=Risk),
                         symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                          symbols = c("***", "**", "*", "ns")),
                         label = "p.signif")
p
ggsave(filename = "checkpoint_boxplot.pdf", plot = p, dpi = 400, width = 17, height = 8)


##############drug#############




rt <- read.table("drug.txt", sep = "\t", header = T, check.names = F)
exp <- read.table("geneExp.txt", sep= "\t", header = T, row.names = 1,check.names = F)

for (Gene in row.names(exp)) {
  x <- as.numeric(exp[Gene, ])
  for (Drug in row.names(drug)) {
    y <- as.numeric(drug[Drug, ])
    corT <- cor.test(x, y, method = "spearman")
    cor <- corT$estimate
    pvalue <- corT$p.value
    if(!is.na(pvalue) & pvalue < 0.05) {
      outVector <- cbind(Gene, Drug, cor,pvalue)
      outTab <- rbind(outTab, outVector)
    }
  }
}
outTab <- outTab[order(as.numeric(as.vector(outTab$pvalue))), ]
write.table(outTab, file= "drugCor.txt", sep= "\t", row.names=F, quote=F)


library(oncoPredict)
library(data.table)
library(gtools)
library(reshape2)
library(ggpubr)
library(openxlsx)


dir='~/Training Data/'
dir(dir)

# [1] "CTRP2_Expr (RPKM, not log transformed).rds"         
# [2] "CTRP2_Expr (TPM, not log transformed).rds"          
# [3] "CTRP2_Res.rds"                                      
# [4] "GDSC1_Expr (RMA Normalized and Log Transformed).rds"
# [5] "GDSC1_Res.rds"                                      
# [6] "GDSC2_Expr (RMA Normalized and Log Transformed).rds"
# [7] "GDSC2_Res.rds"



CTRP2_Expr <- readRDS(file = "CTRP2_Expr (TPM, not log transformed).rds") %>% as.data.frame() 
CTRP2_Res <- readRDS(file = "CTRP2_Res.rds")  %>% as.data.frame() 
mymatrix <- fread("mRNA.txt") %>% as.data.frame()  #读取你自己的表达谱矩阵(normalize.txt)

calcPhenotype(trainingExprData = as.matrix(CTRP2_Expr),
              trainingPtype = as.matrix(CTRP2_Res),
              testExprData = as.matrix(test),
              batchCorrect = 'standardize',  #   "eb" for array, "standardize"  for rnaseq
              powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 10,
              printOutput = TRUE,
              removeLowVaringGenesFrom = 'rawData'
)
resultPtype <- read.csv('./calcPhenotype_Output/DrugPredictions.csv', 
                        header = T , stringsAsFactors = F ,check.names = F)
names(resultPtype)[1] <- "sample"

rsurv$group <- ifelse(rsurv$RS > median(rsurv$RS),"high","low")
rsurv$group <- factor(rsurv$group,levels = c("low","high"))

a = apply(testPtype, 2, function(x){
  x = testPtype[,1]
   wilcox.test(x~rsurv$group)$p.value
})


# Surv cutpoint

 value <- surv_cutpoint(rt, time = "time", event = "status",variables = "riskScore",minprop = 0.1) 
 cut_off <- as.numeric(value[["cutpoint"]][1, 1])
 rt$cut_off <- ifelse(rt$riskScore>cut_off,"High","Low")
fit <- survfit(Surv(time, status) ~ cut_off, data = rt)
pdf("surv_cut_off_test.pdf",width = 6, height = 6.5)
ggsurvplot(fit, 
           data = rt,
           conf.int = FALSE,
           pval = TRUE,
           risk.table = TRUE,
           surv.median.line = "hv",
           add.all = FALSE,
           ggtheme = theme_bw(),
           legend.title = ggplot2::element_blank(),
           legend.labs = c("High","Low"),
           palette = c("#E64B35FF", "#0072B5FF"))

dev.off()



# nomogram


setwd("D:\\LZ\\STAD\\03-nomo")
setwd("C:\\")

getwd()
risk <- read.table("Train_risk.txt",header = T)
cluster <- read.table("cluster_2.txt")
rt<-dplyr::left_join(cluster,risk[,c(1,2:5)],by = "id")
rt$Cluster <- factor(rt$Cluster,c("cluster1","cluster2"))
ggboxplot(rt, x = "Cluster", y = "riskScore", 
          fill = "Cluster",
          palette = c("#E64B35FF","#0072B5FF"),
          outlier.shape = NA,
          bxp.errorbar = T,
) +
  ylim(0,2.5)+
  stat_compare_means(aes(group = Cluster),method = "wilcox.test",label = "p.signif",label.x = 1.5) +
  labs(x = "", y = "RiskScore", color = "")
ggsave("cluster_riskscore.pdf",width = 6,height = 6)
ggsave("cluster_riskscore.tiff",width = 6,height = 6)



clinical <- read.table("indepInput2.txt",stringsAsFactors = FALSE,sep="\t",header = T)

for (i in variables) {
  da <- rt[, c('time', 'status', i)]
  da <- na.omit(da)
  

  if (length(unique(da[[i]])) < 2) {
    warning(paste("变量", i, "的水平数少于2，跳过该变量的回归分析。"))
    next
  }
  

  if (is.character(da[[i]])) {
    da[[i]] <- as.factor(da[[i]])
  }
  

  formula <- as.formula(paste('Surv(time, status) ~', i))

  cox <- coxph(formula, data = da)
  coxSummary <- summary(cox)
  

  HR <- coxSummary$conf.int[ , "exp(coef)"]
  HR.95L <- coxSummary$conf.int[ , "lower .95"]
  HR.95H <- coxSummary$conf.int[ , "upper .95"]
  pvalue <- coxSummary$coefficients[ , "Pr(>|z|)"]
  

  outTab <- rbind(outTab,
                  data.frame(id = i,
                             HR = HR,
                             HR.95L = HR.95L,
                             HR.95H = HR.95H,
                             pvalue = pvalue))
}
print(outTab)



rt = read.table("indepInput2.txt",header=T,sep="\t",check.names=F,row.names=1) 

multiCox=coxph(Surv(time, status) ~ ., data = rt)
multiCoxSum=summary(multiCox)

outTab=data.frame()
outTab=cbind(
  HR=multiCoxSum$conf.int[,"exp(coef)"],
  HR.95L=multiCoxSum$conf.int[,"lower .95"],
  HR.95H=multiCoxSum$conf.int[,"upper .95"],
  pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
outTab=cbind(id=c("Age","Stage","Grade","riskScore"),outTab)
write.table(outTab,file="multiCox_clinical2.xls",sep="\t",row.names = FALSE,quote=F)


cox1 <- cph(Surv(time, status) ~ Age+Stage+Grade+riskScore, surv=T, x=T,
            y=T, time.inc = 1, data = rt) 
cal1 <- calibrate(cox1, cmethod="KM", method="boot", u=1, m=nrow(rt)/3, 02513)
cox2 <- cph(Surv(time, status) ~ riskScore+Age+Stage, surv=T, x=T,
            y=T, time.inc = 3, data = rt) 
cal2 <- calibrate(cox2, cmethod="KM", method="boot", u=3, m=nrow(rt)/3, 02513)  #B means samples number, m=B/3
cox3 <- cph(Surv(time, status) ~ riskScore+Age+Stage, surv=T, x=T,
            y=T,time.inc = 5,data=rt) 
cal3 <- calibrate(cox3, cmethod="KM", method="boot", u=5, m=nrow(rt)/3, 02513)


par(mar = c(10,5,3,2),cex = 1.0)
plot(cal1,lwd=3,lty=2,errbar.col="#58aa5a",xlim = c(0,1),ylim = c(0,1),
     xlab ="Nomogram-Predicted Probability of Survival", ylab="Actual Survival")
lines(cal1[,c('mean.predicted','KM')],type = 'b',lwd = 3,col ="#58aa5a" ,pch = 16)

plot(cal2,lwd=3,lty=2,errbar.col="#f7903c",xlim = c(0,1),ylim = c(0,1),add = T)
lines(cal2[,c('mean.predicted','KM')],type = 'b',lwd = 3,col ="#f7903c" ,pch = 16)

plot(cal3,lwd=3,lty=2,errbar.col="#4e84bd",xlim = c(0,1),ylim = c(0,1),add = T)
lines(cal3[,c('mean.predicted','KM')],type = 'b',lwd = 3,col ="#4e84bd" ,pch = 16)

box(lwd = 1)
abline(0,1,lty = 3,lwd = 3,col = "black")
legend("topleft", 
       legend = c("1-Years","3-Years","5-Years"),
       col =c("#58aa5a","#f7903c","#4e84bd"), 
       lwd = 2,
       cex = 1.2,
       bty = "n")

p <- ggboxplot(rt, x = "Stage", y = "riskScore", 
               fill = "Stage",
               palette = "jco", 
               outlier.shape = NA, 
               bxp.errorbar = TRUE 
) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif") + 
  labs(x = "", y = "RiskScore", color = "") +
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5)) 

# GO KEGG

go_gene_up<-enrichGO(gene = gene$ENTREZID,
                 OrgDb = "org.Hs.eg.db",
                 ont="All",
                 pAdjustMethod = "BH",
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 readable = TRUE)
dotplot(go_gene_up,
        x="GeneRatio",
        color="pvalue",
        showCategory=10,
        split='ONTOLOGY',
        label_format=60)+
    facet_grid(ONTOLOGY~., 
               space='free_y',
               scale='free_y'
    )
	
	
KEGG_enrich = enrichKEGG(gene = gene$ENTREZID, 
                         keyType = "kegg",
                         pAdjustMethod = 'fdr',  
                         organism= "hsa",  
                         qvalueCutoff = 0.05,
                         pvalueCutoff=0.05)
						 
dotplot(KEGG_enrich)

# TMB


library(R.utils)
library(tidyverse)
library(readxl)
library(writexl)
library(maftools)
library(GenVisR)
library(TCGAbiolinks)


GDC<-getGDCprojects()$project_id 
TCGAbiolinks:::getProjectSummary("TCGA-OV")

query <- GDCquery(
  project = "TCGA-OV",  
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  access = "open"
)


GDCdownload(query,method = "api",files.per.chunk = 50) 
GDCprepare(query, save = T,save.filename = "TCGA-OV_SNP.Rdata")
load(file = "TCGA-OV_SNP.Rdata")
maf.luad <- data
risk <- read.table("Train_risk.txt",header = T) 

rt <- read.maf(maf.luad)
outTab <- substr(rt@data$Tumor_Sample_Barcode, 1, 12)
rt <- data.frame(id = outTab,rt@data)


laml <- read.maf("high_risk_input.maf")

plotmafSummary(maf = laml, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE, titvRaw = FALSE)


ggplot(tmb, aes(x=Risk,y = total_perMB_log,color = Risk))+
  geom_violin(aes(fill=NULL),trim=FALSE)+
  geom_beeswarm(cex = 2, priority = "descending", shape = 23) +
  scale_color_manual(values = c( "cornflowerblue","tomato")) +
  theme(axis.line = element_line(colour = "black"),
        panel.background = element_blank(),
        axis.ticks = element_line(),
        axis.text = element_text(color = "black")) + 
  labs(x = "" , y = "TMB")+ 
  stat_summary(fun.y=median, geom="point", size=3.5)+
  stat_compare_means(label.y = max(tmb$total_perMB_log)+0.5, label.x = 1.5, method = "wilcox.test",label = "p.signif")+
  theme(text = element_text(size = 13))






R version 4.4.2 (2024-10-31 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 22631)

Matrix products: default


locale:
[1] LC_COLLATE=Chinese (Simplified)_China.utf8 
[2] LC_CTYPE=Chinese (Simplified)_China.utf8   
[3] LC_MONETARY=Chinese (Simplified)_China.utf8
[4] LC_NUMERIC=C                               
[5] LC_TIME=Chinese (Simplified)_China.utf8    

time zone: Etc/GMT-8
tzcode source: internal

attached base packages:
 [1] stats4    parallel  grid      stats     graphics  grDevices utils    
 [8] datasets  methods   base     

other attached packages:
 [1] rstatix_0.7.2               scales_1.3.0               
 [3] circlize_0.4.16             gplots_3.2.0               
 [5] pheatmap_1.0.12             ggrain_0.0.4               
 [7] linkET_0.0.7.4              GSEABase_1.68.0            
 [9] graph_1.84.0                annotate_1.84.0            
[11] XML_3.99-0.17               AnnotationDbi_1.68.0       
[13] IRanges_2.40.1              S4Vectors_0.44.0           
[15] ConsensusClusterPlus_1.70.0 DOSE_4.0.0                 
[17] RColorBrewer_1.1-3          TSHRC_0.1-6                
[19] magrittr_2.0.3              ggsci_3.2.0                
[21] gridExtra_2.3               ggrepel_0.9.6              
[23] reshape2_1.4.4              WGCNA_1.73                 
[25] fastcluster_1.2.6           dynamicTreeCut_1.63-1      
[27] AnnoProbe_0.1.7             GEOquery_2.74.0            
[29] doParallel_1.0.17           iterators_1.0.14           
[31] foreach_1.5.2               NMF_0.28                   
[33] Biobase_2.66.0              BiocGenerics_0.52.0        
[35] cluster_2.1.6               rngtools_1.5.2             
[37] registry_0.5-1              openxlsx_4.2.7.1           
[39] readxl_1.4.3                IOBR_0.99.0                
[41] GSVA_2.0.4                  e1071_1.7-16               
[43] preprocessCore_1.68.0       limSolve_1.5.7.1           
[45] limma_3.62.1                lubridate_1.9.4            
[47] forcats_1.0.0               stringr_1.5.1              
[49] purrr_1.0.2                 readr_2.1.5                
[51] tidyr_1.3.1                 tidyverse_2.0.0            
[53] survminer_0.5.0             patchwork_1.3.0            
[55] clusterProfiler_4.14.4      tidyHeatmap_1.8.1          
[57] ComplexHeatmap_2.22.0       survival_3.8-3             
[59] ggpubr_0.6.0                tibble_3.2.1               
[61] factoextra_1.0.7            ggplot2_3.5.2              
[63] FactoMineR_2.11             dplyr_1.1.4                

loaded via a namespace (and not attached):
  [1] igraph_2.1.2                ica_1.0-3                  
  [3] plotly_4.10.4               Formula_1.2-5              
  [5] timeROC_0.4                 zlibbioc_1.52.0            
  [7] tidyselect_1.2.1            bit_4.5.0.1                
  [9] clue_0.3-66                 lattice_0.22-6             
 [11] rjson_0.2.23                blob_1.2.4                 
 [13] S4Arrays_1.6.0              png_0.1-8                  
 [15] cli_3.6.3                   ggplotify_0.1.2            
 [17] goftest_1.2-3               textshaping_0.4.1          
 [19] uwot_0.2.2                  dendextend_1.19.0          
 [21] curl_6.0.1                  mime_0.12                  
 [23] evaluate_1.0.1              tidytree_0.4.6             
 [25] leiden_0.4.3.1              stringi_1.8.4              
 [27] backports_1.5.0             httpuv_1.6.15              
 [29] rappdirs_0.3.3              leaps_3.2                  
 [31] splines_4.4.2               prodlim_2024.06.25         
 [33] KMsurv_0.1-5                org.Hs.eg.db_3.20.0        
 [35] rentrez_1.2.3               DT_0.33                    
 [37] sctransform_0.4.1           lpSolve_5.6.23             
 [39] DBI_1.2.3                   HDF5Array_1.34.0           
 [41] jquerylib_0.1.4             genefilter_1.88.0          
 [43] withr_3.0.2                 class_7.3-22               
 [45] systemfonts_1.1.0           enrichplot_1.26.5          
 [47] lmtest_0.9-40               sva_3.54.0                 
 [49] BiocManager_1.30.25         htmlwidgets_1.6.4          
 [51] fs_1.6.5                    SingleCellExperiment_1.28.1
 [53] labeling_0.4.3              SparseArray_1.6.0          
 [55] DESeq2_1.46.0               cellranger_1.1.0           
 [57] MatrixGenerics_1.18.0       flashClust_1.01-2          
 [59] reticulate_1.40.0           zoo_1.8-12                 
 [61] XVector_0.46.0              knitr_1.49                 
 [63] UCSC.utils_1.2.0            timechange_0.3.0           
 [65] caTools_1.18.3              data.table_1.16.4          
 [67] ggtree_3.14.0               rhdf5_2.50.1               
 [69] R.oo_1.27.0                 RSpectra_0.16-2            
 [71] irlba_2.3.5.1               fastDummies_1.7.4          
 [73] gridGraphics_0.5-1          lazyeval_0.2.2             
 [75] yaml_2.3.10                 SpatialExperiment_1.16.0   
 [77] scattermore_1.2             crayon_1.5.3               
 [79] RcppAnnoy_0.0.22            progressr_0.15.1           
 [81] later_1.4.1                 ggridges_0.5.6             
 [83] codetools_0.2-20            base64enc_0.1-3            
 [85] GlobalOptions_0.1.2         Seurat_5.1.0               
 [87] KEGGREST_1.46.0             Rtsne_0.17                 
 [89] shape_1.4.6.1               estimability_1.5.1         
 [91] foreign_0.8-87              pkgconfig_2.0.3            
 [93] xml2_1.3.6                  spatstat.univar_3.1-1      
 [95] GenomicRanges_1.58.0        aplot_0.2.4                
 [97] scatterplot3d_0.3-44        spatstat.sparse_3.1-0      
 [99] ape_5.8-1                   viridisLite_0.4.2          
[101] gridBase_0.4-7              xtable_1.8-4               
[103] car_3.1-3                   plyr_1.8.9                 
[105] httr_1.4.7                  tools_4.4.2                
[107] globals_0.16.3              SeuratObject_5.0.2         
[109] htmlTable_2.4.3             broom_1.0.7                
[111] checkmate_2.3.2             nlme_3.1-166               
[113] survMisc_0.5.6              digest_0.6.37              
[115] numDeriv_2016.8-1.1         Matrix_1.7-1               
[117] farver_2.1.2                tzdb_0.4.0                 
[119] gghalves_0.1.4              yulab.utils_0.2.0          
[121] pec_2023.04.12              viridis_0.6.5              
[123] rpart_4.1.23                glue_1.8.0                 
[125] cachem_1.1.0                polyclip_1.10-7            
[127] Hmisc_5.2-1                 generics_0.1.3             
[129] Biostrings_2.74.1           mvtnorm_1.3-2              
[131] parallelly_1.41.0           pkgload_1.4.0              
[133] statmod_1.5.0               impute_1.80.0              
[135] RcppHNSW_0.6.0              ragg_1.3.3                 
[137] ScaledMatrix_1.14.0         carData_3.0-5              
[139] pbapply_1.7-2               httr2_1.0.7                
[141] SummarizedExperiment_1.36.0 glmnet_4.1-8               
[143] spam_2.11-0                 gson_0.1.0                 
[145] utf8_1.2.4                  gtools_3.9.5               
[147] ggsignif_0.6.4              timereg_2.0.6              
[149] shiny_1.10.0                lava_1.8.0                 
[151] GenomeInfoDbData_1.2.13     R.utils_2.12.3             
[153] rhdf5filters_1.18.0         memoise_2.0.1              
[155] rmarkdown_2.29              R.methodsS3_1.8.2          
[157] future_1.34.0               RANN_2.6.2                 
[159] Cairo_1.6-2                 ggpp_0.5.8-1               
[161] km.ci_0.5-6                 spatstat.data_3.1-4        
[163] rstudioapi_0.17.1           spatstat.utils_3.1-1       
[165] hms_1.1.3                   fitdistrplus_1.2-1         
[167] munsell_0.5.1               cowplot_1.1.3              
[169] colorspace_2.1-1            rlang_1.1.4                
[171] quadprog_1.5-8              GenomeInfoDb_1.42.1        
[173] sparseMatrixStats_1.18.0    dotCall64_1.2              
[175] ggtangle_0.0.6              mgcv_1.9-1                 
[177] xfun_0.49                   multcompView_0.1-10        
[179] coda_0.19-4.1               TH.data_1.1-2              
[181] matrixStats_1.4.1           emmeans_1.10.6             
[183] abind_1.4-8                 GOSemSim_2.32.0            
[185] treeio_1.30.0               Rhdf5lib_1.28.0            
[187] bitops_1.0-9                promises_1.3.2             
[189] RSQLite_2.3.9               qvalue_2.38.0              
[191] sandwich_3.1-1              fgsea_1.32.2               
[193] DelayedArray_0.32.0         proxy_0.4-27               
[195] GO.db_3.20.0                compiler_4.4.2             
[197] beachmat_2.22.0             polynom_1.4-1              
[199] listenv_0.9.1               Rcpp_1.0.13-1              
[201] edgeR_4.4.1                 BiocSingular_1.22.0        
[203] tensor_1.5                  MASS_7.3-61                
[205] BiocParallel_1.40.0         spatstat.random_3.3-2      
[207] R6_2.5.1                    fastmap_1.2.0              
[209] multcomp_1.4-26             fastmatch_1.1-6            
[211] ROCR_1.0-11                 rsvd_1.0.5                 
[213] nnet_7.3-19                 gtable_0.3.6               
[215] KernSmooth_2.23-24          miniUI_0.1.1.1             
[217] deldir_2.0-4                htmltools_0.5.8.1          
[219] bit64_4.5.2                 spatstat.explore_3.3-3     
[221] lifecycle_1.0.4             zip_2.3.1                  
[223] sass_0.4.9                  vctrs_0.6.5                
[225] spatstat.geom_3.3-4         ggfun_0.1.8                
[227] sp_2.1-4                    future.apply_1.11.3        
[229] bslib_0.8.0                 pillar_1.10.0              
[231] magick_2.8.5                locfit_1.5-9.10            
[233] jsonlite_2.0.0              GetoptLong_1.0.5  





