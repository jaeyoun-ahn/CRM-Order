load("data.RData")
head(data)

dim(data)
length( unique(data$PolicyNum) )
data$col.freq<-data$FreqCN+data$FreqCO         #Collision old and new
data$col.Cov<-data$CoverageCN+data$CoverageCO  #Coverage old and new

index<-(data$CoverageCN>0 & data$CoverageCO>0)
data.train<-data[index,]
dim(data.train)
length(unique(data.train$PolicyNum))

mycov<-sort(data.train$col.Cov)
length(mycov)
#data.train$col.Cov.Idx<- as.factor((data.train$col.Cov>0.635)  +1)
data.train$col.Cov.Idx<- as.factor((data.train$col.Cov>mycov[489])+(data.train$col.Cov>mycov[978])  )
unique(data.train$col.Cov.Idx)

#Define frequency and severity of collision of old and new
data.train$n <-data.train$col.freq
data.train$s <- data.train$yAvgCN * data.train$FreqCN   +  data.train$yAvgCO * data.train$FreqCO


#Define frequency and severity of collision of old and new
index2<-(data.train$col.freq>0)
data.train.sev<-data.train[index2,]
data.train.sev$m<- (data.train.sev$yAvgCN * data.train.sev$FreqCN   +  data.train.sev$yAvgCO * data.train.sev$FreqCO)/(data.train.sev$FreqCN+data.train.sev$FreqCO)


load("dataout.RData")
head(dataout)

# Check whether the data is is the set
x<-c(1,2,3,4,5)
y<-c(2,4,6, 2)
# match(y, x)
y %in% x

# Out of test data, use index which is from the training data & coverage>0
out.idx1 <- dataout$PolicyNum %in% data.train$PolicyNum
out.idx2 <- dataout$CoverageCO>0 & dataout$CoverageCN>0
out.idx <- out.idx1 & out.idx2
length( unique(data.train$PolicyNum) )
sum(out.idx)
data.valid<-dataout[out.idx,] #test data


# Now, define explanatory variable in test data. 
# (I am not sure the explanatory variable will be ever used or not.)
out.idx.sev<- data.valid$PolicyNum %in% data.train$PolicyNum
data.valid$col.freq<-data.valid$FreqCN+data.valid$FreqCO
data.valid$col.Cov<-data.valid$CoverageCN+data.valid$CoverageCO
data.valid$col.Cov.Idx<-as.factor((data.valid$col.Cov>mycov[489])+(data.valid$col.Cov>mycov[978])  )
#data.valid$col.Cov.Idx<- as.factor((data.valid$col.Cov>0.635)  +1)
data.valid$s <- data.valid$yAvgCN * data.valid$FreqCN   +  data.valid$yAvgCO * data.valid$FreqCO
data.valid$n <- data.valid$FreqCN   +   data.valid$FreqCO

