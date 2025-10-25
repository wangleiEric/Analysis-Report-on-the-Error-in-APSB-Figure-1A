######Video source: https://ke.biowolf.cn
######生信自学网: https://www.biowolf.cn/
######微信公众号：biowolf_cn
######合作邮箱：biowolf@foxmail.com
######答疑微信: 18520221056

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("limma")


#引用包
library(limma)

inputFile="gene_matrix.txt"     #表达数据文件
conFile="control.txt"               #对照组的样品信息文件
treatFile="IPF.txt"             #实验组的样品信息文件
geoID="GSE99621"                #GEO数据库研究的id
setwd("I:\\IPF\\GSE99621\\003标准化")      #设置工作目录

#读取输入文件，并对输入文件整理

rt=read.table(inputFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
rt=avereps(data)
# === 新增：过滤低表达基因（在超过50%样本中表达量为0的基因）===
cat("过滤前基因数量:", nrow(rt), "\n")
cat("过滤前样本数量:", ncol(rt), "\n")

# 计算每个基因中0值的比例
zero_ratio <- rowSums(rt == 0) / ncol(rt)

# 保留在至少50%样本中表达量不为0的基因
keep_genes <- zero_ratio <= 0.5  # 注意这里是 <= 0.5，表示0值比例不超过50%

# 应用过滤
rt_filtered <- rt[keep_genes, ]

cat("过滤后基因数量:", nrow(rt_filtered), "\n")
cat("过滤后样本数量:", ncol(rt_filtered), "\n")
cat("过滤掉的基因数量:", nrow(rt) - nrow(rt_filtered), "\n")

# 可选：查看被过滤基因的0值比例分布
cat("\n被过滤基因的0值比例统计:\n")
print(summary(zero_ratio[!keep_genes]))

# 用过滤后的矩阵替换原来的rt
rt <- rt_filtered

#如果数据没有取log2, 会对数据自动取log2
qx=as.numeric(quantile(rt, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC=( (qx[5]>100) || ( (qx[6]-qx[1])>50 && qx[2]>0) )
if(LogC){
  rt[rt<0]=0
  rt=log2(rt+1)}
data=normalizeBetweenArrays(rt)

#读取样品信息的文件(对照组和实验组)
sample1=read.table(conFile, header=F, sep="\t", check.names=F)
sample2=read.table(treatFile, header=F, sep="\t", check.names=F)
sampleName1=gsub("^ | $", "", as.vector(sample1[,1]))
sampleName2=gsub("^ | $", "", as.vector(sample2[,1]))
conData=data[,sampleName1]
treatData=data[,sampleName2]
data=cbind(conData,treatData)
conNum=ncol(conData)
treatNum=ncol(treatData)

#输出所有基因矫正后的表达量
Type=c(rep("Control",conNum),rep("Treat",treatNum))
outData=rbind(id=paste0(colnames(data),"_",Type),data)
write.table(outData,file=paste0(geoID,".normalize.txt"),sep="\t",quote=F,col.names=F)


######Video source: https://ke.biowolf.cn
######生信自学网: https://www.biowolf.cn/
######微信公众号：biowolf_cn
######合作邮箱：biowolf@foxmail.com
######答疑微信: 18520221056

