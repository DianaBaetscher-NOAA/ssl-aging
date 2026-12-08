#! /usr/bin/python

#Runs vsearch on all pairs of .FASTQ files in a directory from a MiSeq run to make consensus .FASTA seqs
#input is -in /path/to/input/folder/
#output is -out /path/to/output/folder/name/

# Useage python ~/Python\.py -in /home/simon/Desktop/LCtest/ -out /home/simon/Desktop/LCout/

import sys
import os
import subprocess
import shutil

MERGEDlist=[]

#Get arguments from the command line
argsIn=sys.argv[1:]
for a in range(len(argsIn)):	
	if argsIn[a]=='-in':
		directory=argsIn[a+1]
	if argsIn[a]=='-out':
		outdir=argsIn[a+1]
		
#Unzip any .ZIP archives in the input directory
cmd=['gzip','-rdv',directory]
subprocess.call(cmd)

#If there there are outup drectories, wipe them first. Make new ones
if os.path.exists(outdir):
	shutil.rmtree(outdir)
os.mkdir(outdir)
    
def vsearchMerge(fq1,fq2):
    #Merge reads
    nm1=fq1.split('/')
    nm2=nm1[-1]
    nm3=nm2.split('_R1_')
    nm4=nm3[0]
    output=outdir+nm4+'_MERGED.fastq'
    cmd=['vsearch', '-fastq_mergepairs', fq1, '-reverse', fq2,'-fastqout',output,'-fastq_allowmergestagger','-fastq_truncqual','3','-fastq_minmergelen','80','-fastq_maxmergelen','200']
    subprocess.call(cmd)
    
    #Convert to FASTA
    output2=outdir+nm4+'_MERGED.fasta'
    MERGEDlist.append(output2)
    cmd2=['vsearch','-fastq_filter', output, '-fastaout',output2]
    subprocess.call(cmd2)
    
#Get .fastq files to be filtered
files=os.listdir(directory)
fastqfiles=[]
for a in files:
	b=a.split('.')
	if len(b)>1:
		if b[1]=='fastq':
			 i1=a.find('_R1_')
			 i2=a.find('_R2_')
			 if i1>-1 or i2>-1:
				 fastqfiles.append(a)
				 
#print(files)
#print(fastqfiles)

#Make tuple list of R1 and R2 reads
Rfiles=[]			
for a in fastqfiles:
    i1=a.find('_R1_')
    if i1>-1:
        #assume there is an R2 file and check for it
        r2=a.replace('_R1_','_R2_')
        i2=fastqfiles.index(r2)
        if i2>-1:
            Rfiles.append((a,r2))
            
print(Rfiles)

#conversion to .fasta
for a in Rfiles:
   vsearchMerge(directory+'/'+a[0],directory+'/'+a[1])
   







