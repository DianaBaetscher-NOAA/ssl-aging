
# Perform Pearson's correlation on methylation scores
df = read.csv('SSL_bioinformatics_July2026/Data_2_CpG_scores_NaN_imputed_for_correlation_dr.csv')

names=colnames(df)

for (x in 2:32)
  {
  print(names[x])
  print(cor(df[,1],df[,x]))
}


