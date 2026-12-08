import sys
import os
import argparse

#Read a fasta file and return dictionary of names:sequences
def readFasta(tex):
    lines=tex.split('>')[1:]
    D={}
    for a in lines:
        line=a.split('\n')
        name=line[0]
        seq=''.join(line[1:])+'\n'
        D[name]=seq
    return D

#Find indices of multi character substrings in a string
def find_idx(string,ch):
    w=len(ch)
    return [i for i in range(0,len(string)-w) if string[i:i+w]==ch]

#Make a list of mers that include all combinations of C/T at CpG sites
def bsCombinations(seq):
    r=['']
    for a in range(len(seq)):
        if a<len(seq)-1 and seq[a]=='C'and seq[a+1] == 'G':
            q=r.copy()
            for b in range(len(r)):
                r[b]=r[b]+'T'
            for b in range(len(q)):
                q[b]=q[b]+'C'
            r=r+q
        else:
            for b in range(len(r)):
                if seq[a]=='C':
                    r[b]=r[b]+'T'
                else:
                    u=seq[a]
                    u=u.upper()
                    r[b]=r[b]+u
    return r

# Split unconverted sequences by CpG-associated k-mers and make databases for 
# expected bisulfite-converted methylated and unmethylated versions.
def makeRefDB(refs):
    k53=4
    mD={}
    uD={}
    report='\nCpG sites in reference .fasta file\n\n'
    f=readFasta(refs)
    for a in f:
        name=a
        report=report+name+'\n'
        report=report+f[a]+'\n'
        xs=find_idx(f[a],'CG')
        report=report+'Reference fragment '+str(len(f[a]))+' bases long.\n'+str(len(xs))+' CpG site positions:'
        sites=''
        for x in xs:
            sites=sites+str(x+1)+','
        report=report+sites+'\n\n'
        for x in range(len(xs)):
            fivethree=f[a][xs[x]-k53:xs[x]+k53+2]
            report=report+str(xs[x]+1)+'_'+fivethree+'\n'
            combos=(bsCombinations(fivethree))
            for c in combos:
                report=report+c+','
            report=report+'\n\n'
            for c in combos:
                title=name+'_'+str(xs[x]+1)
                if c[k53]=='C':
                    if title in mD:
                        mD[title]=mD[title]+[c]
                    else:
                        mD[title]=[c]
                if c[k53]=='T':
                    if title in uD:
                        uD[title]=uD[title]+[c]
                    else:
                        uD[title]=[c]
        report=report+'\n\n'
    return mD,uD,report

#Make a hash table of mer:marker+meth_count and marker:unmeth_count
def hashMers(marker,mD,uD):
    h={}
    for a in mD:
        for b in mD[a]:
            if marker+a+'_meth_' in h:
                print('warning - duplicate key')
            else:
                h[b]=marker+a+'_meth'
    for a in uD:
        for b in uD[a]:
            if marker+a+'_unmeth_' in h:
                print('warning - duplicate key')
            else:
                h[b]=marker+a+'_unmeth'
    return h

#Count the incidence of each mer in a fasta file
def mersInSample(fastaFile,hm):
    mers=hm.keys()
    counts={}
    for mer in mers:
        counts[mer]=0
    for mer in mers:
        hits=fastaFile.count(mer)
        if hits:
            counts[mer]=hits
    return counts

#Combine counts for different mers mapping to one CpG site
def aggregateMerCounts(hMers,merCounts):
    resultList=list(hMers.values())
    resultList=list(set(resultList))
    resultList.sort()
    resultD={}
    for a in resultList:
        resultD[a]=0
    for a in merCounts:
        count=merCounts[a]
        merID=hMers[a]
        resultD[merID]=resultD[merID]+count
    return resultD

#Information for the output files
def resultsHeaders(results):
    out='Sample,'
    out2='Sample,'
    site=''
    oldSite=''
    for a in results:
        bits=a.split('_')
        site=str(bits[0]+'_'+bits[1])
        out=out+a+','
        if site==oldSite:
            out2=out2+site+'_ratio,'
        oldSite=site
    return out+'\n',out2+'\n'

#For each line of the results...
def resultsLine(args,results):
    out=''
    out2=''
    site=''
    oldSite=''
    oldValue=0
    for a in results:
        bits=a.split('_')
        site=str(bits[0]+'_'+bits[1])
        value=results[a]
        out=out+str(value)+','
        if site==oldSite:
            if value and oldValue:
                if int(value)+int(oldValue)>args.minimum_reads:
                    if oldValue:
                        #CpG methylation here
                        ratio=str(float(oldValue)/(float(value+oldValue)))
                        out2=out2+ratio
                    else:
                        out2=out2+'Nan'
                else:
                    out2=out2+'Nan'
            else:
                out2=out2+'Nan'
            out2=out2+','
        oldValue=value
        oldSite=site
    return out+'\n',out2+'\n'


def main():
    #Find location of script
    defaultDir=os.path.dirname(__file__)+'/'

    #Get arguments from the command line    
    parser = argparse.ArgumentParser()
    parser.add_argument('-ref','--reference_file', type=str, default=defaultDir+'Ej_reference_amplicons.fa')
    parser.add_argument('-in','--input_directory', type=str, default=defaultDir+'fasta_for_CpG_scoring.')
    parser.add_argument('-out','--output_directory', type=str, default=defaultDir+'CpG_methylation_results')
    parser.add_argument('-minR','--minimum_reads', type=int,default=100,help='The minimum numnber of combined methylated and unmethylated reads required for scoring a site.')
    args = parser.parse_args()

    defaultDir=os.path.dirname(__file__)+'/'
    if not os.path.isdir(args.input_directory):
        print('\nInput directory not specified. New directory for input made: '+ args.input_directory+'\n')
        os.mkdir(args.input_directory)

    if not os.path.isdir(args.output_directory):
        print('\nOutput directory not specified. New directory for input made: '+ args.output_directory+'\n')
        os.mkdir(args.output_directory)

    # Analyse the reference .fasta file of fragments in mix
    with open(args.reference_file) as refFile:
        refs = refFile.read()
    mD, uD, report = makeRefDB(refs)
    hMers = hashMers('', mD, uD)

    # Go through a folder of .fa files, open and analyse them for mer incidence
    files=os.listdir(args.input_directory)
    fileList=[]
    for f in files:
        g=f.split('.')
        if len(g)>1:
            if g[1]=='fa' or g[1]=='fasta':
                fileList.append(args.input_directory+'/'+f)
    fileList.sort()
    output1=''
    output2=''
    print('\nReading files:\n')
    for fastaFile in fileList:
        print(fastaFile)
        fileName=fastaFile.split('/')[-1]
        pathin=open(fastaFile,'r')
        data=pathin.read()
        merCounts=mersInSample(data,hMers)
        results=aggregateMerCounts(hMers,merCounts)
        line1,line2=resultsLine(args,results)
        output1=output1+fileName+','+line1
        output2=output2+fileName+','+line2

    header1,header2=resultsHeaders(results)
    output1=header1+output1
    output2=header2+output2

    # File output
    with open(os.path.join(args.output_directory, 'CpG_counts.csv'), 'w') as pathout1:
        pathout1.write(output1)
    with open(os.path.join(args.output_directory, 'CpG_scores.csv'), 'w') as pathout2:
        pathout2.write(output2)
    with open(os.path.join(args.output_directory, 'CpG reference sites report.txt'), 'w') as pathout3:
        pathout3.write(report)
    print('\nOutput written to: '+args.output_directory+'\n')

if __name__ == '__main__':
    main()