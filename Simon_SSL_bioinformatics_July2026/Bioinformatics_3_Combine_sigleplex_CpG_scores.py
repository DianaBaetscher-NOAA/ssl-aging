import pandas as pd

#Anaconda environment

csvFilePath='/Users/273915i/Desktop/CpG_scores.csv'
df=pd.read_csv(csvFilePath)
column_names=list(df.columns.values)

marker='FOXD3'
df1 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df1 = df1.reset_index(drop=True)
df1.drop(columns_drop, axis=1, inplace=True)

marker='HCN1'
df2 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df2 = df2.reset_index(drop=True)
df2.drop(columns_drop, axis=1, inplace=True)

marker='HOXB9'
df3 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df3 = df3.reset_index(drop=True)
df3.drop(columns_drop, axis=1, inplace=True)

marker='HSPA2'
df4 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df4 = df4.reset_index(drop=True)
df4.drop(columns_drop, axis=1, inplace=True)

marker='IGF2BP3'
df5 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df5 = df5.reset_index(drop=True)
df5.drop(columns_drop, axis=1, inplace=True)

marker='MDGA'
df6 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df6 = df6.reset_index(drop=True)
df6.drop(columns_drop, axis=1, inplace=True)

marker='OTP'
df7 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df7 = df7.reset_index(drop=True)
df7.drop(columns_drop, axis=1, inplace=True)

marker='PBX3'
df8 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df8 = df8.reset_index(drop=True)
df8.drop(columns_drop, axis=1, inplace=True)

marker='POU4F1'
df9 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df9 = df9.reset_index(drop=True)
df9.drop(columns_drop, axis=1, inplace=True)

marker='SLC'
df10 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df10 = df10.reset_index(drop=True)
df10.drop(columns_drop, axis=1, inplace=True)

marker='LOC1139'
df11 = df[df['Sample'].str.contains(marker)]
columns_drop = []
for a in column_names:
	if marker not in a:
		columns_drop.append(a)
df11 = df11.reset_index(drop=True)
df11.drop(columns_drop, axis=1, inplace=True)

markers=['FOXD3','HCN1','HOXB9','HSPA2','IGF2BP3','LOC','MDGA2','OTP','PBX3','POU4F1','SLC']

df0=pd.concat([df1,df2,df3,df4,df5,df6,df7,df8,df9,df10,df11], axis=1)
df0.to_csv('~/Desktop/test1.csv', index=False) 



