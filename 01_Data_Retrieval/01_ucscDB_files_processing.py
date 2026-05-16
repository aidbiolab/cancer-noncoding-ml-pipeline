
def REPs():
	#Shows the files in ups and dws folders (Upstream and Downstream Regions)
	glU = os.listdir('./data/db/ups/')
	glD = os.listdir('./data/db/dws/')
	print(*(f'ups/{item}' for item in sorted(glU)), sep='\n')
	print('\n')
	print(*(f'dws/{item}' for item in sorted(glD)), sep='\n')

	repdic = {
		'AluS':['SINE', 0],
		'AluJ':['SINE', 1],
		'AluY':['SINE', 2],
		'MIR':['SINE', 3],
		'L1':['LINE', 4],
		'L2':['LINE', 5],
		'Simple_repeat':['Simple_repeat', 6]}


	file = input('Write the name of the file Repeats.txt that is in the ./data/db/ups or dws, e.g. ups/H_reps_D.txt: ')
	fn = file.split('.')[0].replace('/', '_')
	file = open(f'./data/db/{file}')
	rfile = file.readline()
	Repval = {}

	while rfile!='':		
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			Repval[keygene]=[0]*len(repdic)
		if "#" not in rfile[0]:
			rs = int(rfile.split()[5])
			re = int(rfile.split()[6])
			rz = re-rs
			for r in repdic:
				if r in rfile and repdic[r][0] in rfile:
					rpst = repdic[r][1]
					Repval[keygene][rpst]+=rz
		rfile = file.readline()

	ranexp = input('Write the range of exploration in bp, e.g. 5000: ')
	out = open(f'./outputs_files_processing/{fn}.count.tsv', 'w')
	for i in Repval:
		values = ''
		for v in Repval[i]:
			value = round(v/float(ranexp), 4)
			values+=f'\t{value}'
		out.write(f'{i}{values}\n')

def HMC():
	#Show files
	cod = os.listdir('./data/db/coding')
	print (*sorted(cod), sep='\n')

	#file = '05_HomologousMissenseConstraint_Coding.txt'
	file = input('Type the name of the HMC file in ./data/coding folder, e.g. HMCcolon.txt: ')
	fn = file.split('.')[0]
	file = open(f'./data/db/coding/{file}')
	rfile = file.readline()
	HMC = {}
	keygene, hmc = '', 0
	while rfile!='':
		#print (rfile)
		
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			HMC[keygene]=[0,0]
			val = 0
		if "#" not in rfile[0]:
			valt = rfile.split()[3].split(',')
			val = 0
			for i in valt:
				val+=float(i)

			val = val/len(valt)
			
			HMC[keygene][0]+=1
			HMC[keygene][1]+=val

		rfile = file.readline()
	out = open(f'./outputs_files_processing/coding_{fn}.count.tsv', 'w')
	for i in HMC:
		c = 0
		for j in HMC[i]:
			a = float(HMC[i][0])
			b = float(HMC[i][1])
			if a>0:
				c=round(b/a,3)
		out.write(f'{i}\t{c}\n')

def tcga():
	#This function count the number of tissues with expression, the average of expression for a trancript
	#with the highest expression, and the number of transcripts expresed.
	#Show files
	cod = os.listdir('./data/db/coding')
	print (*sorted(cod), sep='\n')

	#file = 'G_tcgaGeneExpre.txt'
	file = input('Type the name of the tcgaGeneExpre file in ./data/coding folder, e.g. G_tcgaGeneExpr.txt: ')
	fn = file.split('.')[0]
	file = open(f'./data/db/coding/{file}')
	rfile = file.readline()
	TCGA = {}
	keygene, tcgaT, tcgaV, nTransc = '', 0, 0, 0 #T=Number of tissues, and  V=Value of expression
	while rfile!='':
		#print (rfile)
		
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			#print (keygene)
			TCGA[keygene]=[0,0,0]
			tcgaT, tcgaV, nTransc = 0, 0, 0

		if "#" not in rfile[0]:
			nTransc +=1
			valt = rfile.split()[8].split(',')
			tcgaT, tcgaV = 0, 0 
			for i in valt:
				if float(i)>0:
					tcgaT+=1
					tcgaV+=float(i)
			exp = 0
			if tcgaT>0:
				exp = round(tcgaV/tcgaT,3)
			#It is an ajust to save the most expressed product
			if exp>TCGA[keygene][1]:
				TCGA[keygene][1]=exp

			#It is an ajust to save the total of expressed products
			if nTransc>TCGA[keygene][2]:
				TCGA[keygene][2]=nTransc

			#It is to save the total of tissues
			if tcgaT>TCGA[keygene][0]:
				TCGA[keygene][0]=tcgaT

		rfile = file.readline()
	out = open(f'./outputs_files_processing/coding_{fn}.count.tsv', 'w')
	for i in TCGA:
		info = ""
		for j in TCGA[i]:
			info+=f'\t{j}'
		out.write(f'{i}{info}\n')
		

def Uniprot():
	#this code counts the number of variants per gene that affect the proteins significantly by UniProt annotations
	gl = os.listdir('./data/db/coding/')
	print(*sorted(gl), sep='\n')
	file = input('Type the name of the UniProtVariants file in ./data/db/coding/, e.g. G_UniprotVariants.txt: ')
	fn = file.split('.')[0]
	file = open(f'./data/db/coding/{file}')
	rfile = file.readline()
	nVAR = {}
	keygene= ''
	while rfile!='':
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			nVAR[keygene]=0

		if "#" not in rfile[0]:
			#print (rfile)
			nVAR[keygene]+=1

		rfile = file.readline()

	out = open(f'./outputs_files_processing/coding_{fn}.count.tsv', 'w')
	for i in nVAR:
		ni = nVAR[i]
		out.write(f'{i}\t{ni}\n')

	
def Recomv():
	#Shows the files in ups and dws folders (Upstream and Downstream Regions)
	glU = os.listdir('./data/db/ups/')
	glD = os.listdir('./data/db/dws/')
	print(*(f'ups/{item}' for item in sorted(glU)), sep='\n')
	print('\n')
	print(*(f'dws/{item}' for item in sorted(glD)), sep='\n')
	
	file = input('Type the name of the RecomAvg file in ./data/db/ups or dws, e.g. ups/RecomAvgTest.txt: ')
	fn = file.split('.')[0].replace('/', '_')
	file = open(f'./data/db/{file}')
	rfile = file.readline()
	Recomv = {}
	keygene, rec = '', 0
	while rfile!='':
		#print (rfile)
		
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			Recomv[keygene]=0
			rv = 0
		if "#" not in rfile[0]:
			rvt = rfile.split()[3].split(',')
			rv = 0
			for i in rvt:
				rv+=float(i)
			rv = round (rv/len(rvt),3)
			Recomv[keygene]+=rv

		rfile = file.readline()
	out = open(f'./outputs_files_processing/{fn}.count.tsv', 'w')
	for i in Recomv:
		ni = Recomv[i]
		out.write(f'{i}\t{ni}\n')	

def DNaseSignal():
	#Shows the files in ups and dws folders (Upstream and Downstream Regions)
	glU = os.listdir('./data/db/ups/')
	glD = os.listdir('./data/db/dws/')
	print(*(f'ups/{item}' for item in sorted(glU)), sep='\n')
	print('\n')
	print(*(f'dws/{item}' for item in sorted(glD)), sep='\n')
	
	###
	#file = '03_DNaseSignal_NonCoding.txt'
	file = input('Type the name of the DNaseSignal file in ./data/db/ups or dws, e.g. ups/DNaseSignalColon.txt: ')
	fn = file.split('.')[0].replace('/', '_')
	file = open(f'./data/db/{file}')
	rfile = file.readline()
	DNase = {}
	keygene, DNaseval = '', 0
	while rfile!='':
		#print (rfile)
		
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			DNase[keygene]=[0,0]
			DNaseval = 0
		if "#" not in rfile[0]:
			DNasevalt = rfile.split()[3].split(',')
			DNaseval = 0
			for i in DNasevalt:
				DNaseval+=float(i)

			DNaseval = DNaseval/len(DNasevalt)
			
			DNase[keygene][0]+=1
			DNase[keygene][1]+=DNaseval

		rfile = file.readline()
	out = open(f'./outputs_files_processing/{fn}.count.tsv', 'w')
	for i in DNase:
		c = 0
		for j in DNase[i]:
			a = float(DNase[i][0])
			b = float(DNase[i][1])
			if a>0:
				#c = round(b / a, 3)
				c = round(b/a,3)
		out.write(f'{i}\t{c}\n')

def JasparTF():
	#Shows the files in ups and dws folders (Upstream and Downstream Regions)
	glU = os.listdir('./data/db/ups/')
	glD = os.listdir('./data/db/dws/')
	print(*(f'ups/{item}' for item in sorted(glU)), sep='\n')
	print('\n')
	print(*(f'dws/{item}' for item in sorted(glD)), sep='\n')

	file = input('Type the name of the JasparTF file in ./data/db/ups/ or dws/, e.g. dws/G_jTF_D.txt: ')
	fn = file.split('.')[0].replace('/', '_')
	file = open(f'./data/db/{file}')
	rfile = file.readline()
	nTF = {}
	keygene= ''
	while rfile!='':
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			nTF[keygene]=0

		if "#" not in rfile[0]:
			#print (rfile)
			nTF[keygene]+=1

		rfile = file.readline()

	out = open(f'./outputs_files_processing/{fn}.count.tsv', 'w')
	ranexp = int(input('Write the range of exploration in bp, e.g. 5000: '))
	for i in nTF:
		ni = round(nTF[i]/ranexp,3) # This is a relation of the number of TF by bp. It is used to normalize the number of TF binding sites per gene
		out.write(f'{i}\t{ni}\n')

def CpGisland():
	#Shows the files in ups and dws folders (Upstream and Downstream Regions)
	glU = os.listdir('./data/db/ups/')
	glD = os.listdir('./data/db/dws/')
	print(*(f'ups/{item}' for item in sorted(glU)), sep='\n')
	print('\n')
	print(*(f'dws/{item}' for item in sorted(glD)), sep='\n')
	
	

	#file = '01_CpGislands_NonCoding.txt'
	file = input('Type the name of the CpGisland file in ./data/db/ups or dws, e.g. ups/CpGislandsColon.txt: ')
	fn = file.split('.')[0].replace('/', '_')
	file = open(f'./data/db/{file}')
	rfile = file.readline()
	CpG = {}
	keygene, cpgsize = '', 0
	while rfile!='':
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			CpG[keygene]=0
			cpgsize = 0
		if "#" not in rfile[0]:
			cpgsize = int(rfile.split()[4])
			CpG[keygene]+=cpgsize

		rfile = file.readline()
	out = open(f'./outputs_files_processing/{fn}.count.tsv', 'w')
	for i in CpG:
		ni = CpG[i]
		out.write(f'{i}\t{ni}\n')
	
def geneinteraction():
	gl = os.listdir('./data/db/coding/')
	print(*sorted(gl), sep='\n')
	#file = open('./GeneInteraction.txt')
	file = input('Type the name of the GeneInteraction file in ./data/db/coding/, e.g. GeneInteractionColon.txt: ')
	fn = file.split('.')[0]
	file = open(f'./data/db/coding/{file}')
	rfile = file.readline()
	ninte = {}
	keygene, inte = '', 0
	while rfile!='':
		if "# region=chr" in rfile:
			keygene = rfile.split('=')[1].strip()
			ninte[keygene]=0
			inte = 0
		if "#" not in rfile[0]:
			inte = len(rfile.split()[4].split(","))
			ninte[keygene]+=inte

		rfile = file.readline()
	out = open(f'./outputs_files_processing/coding_{fn}.count.tsv', 'w')
	for i in ninte:
		ni = ninte[i]
		out.write(f'{i}\t{ni}\n')
	
def oncoKB():
	file = open('./data/db/cancerGeneList_OncoKB.tsv')
	rfile = file.readline()
	dicOncoKB = {}
	ctypes = ['ONCOGENE', 'TSG', 'ONCOGENE_AND_TSG', 'INSUFFICIENT_EVIDENCE']
	while rfile!='':
		l = rfile.split()
		gname = l[0]
		gtype = "KNOWN"
		for i in ctypes:
			if i in rfile:
				gtype = i
		dicOncoKB[gname] = gtype
		rfile = file.readline()
	return(dicOncoKB)

def getgenes(dicOncoKB):
	gl = os.listdir('./data/glist')
	print(*sorted(gl), sep='\n')
	listgene = input('name of the genelist file showed above: ')
	filegen = f'./data/glist/{listgene}'
	nameout = listgene.split('.')[0]
	genelist = []
	chrs = [
	"chr1",
	"chr2",
	"chr3",
	"chr4",
	"chr5",
	"chr6",
	"chr7",
	"chr8",
	"chr9",
	"chr10",
	"chr11",
	"chr12",
	"chr13",
	"chr14",
	"chr15",
	"chr16",
	"chr17",
	"chr18",
	"chr19",
	"20",
	"chr21",
	"chr22",
	"chrX",
	"chrY"]
	filegen = open(filegen)
	rfilegen =  filegen.readline()
	while rfilegen!='':
		genelist+= [rfilegen.split()[0]]
		rfilegen =  filegen.readline()		
	#Load genes from the humana genome refseq file, downloaded from UCSC Genome Browser	
	fileall = './data/db/refseq.txt'
	infogen = {}
	file = open(fileall)
	rfile = file.readline()
	while rfile != '':
		for g in genelist:
			if g in rfile:	
				l = rfile.split()
				chr = l[2]
				if chr in chrs:
					str = l[3]
					sg = int(l[4])
					eg = int(l[5])
					nex = l[8]
					sz = eg-sg
					cod = f'{chr}:{sg}-{eg}'
					#ONCOTYPE CLASSIFICATION
					ctype = 'UNKNOW'
					if g in dicOncoKB:
						ctype = dicOncoKB[g]
						
					#Definition UP and DOWN stream
					if str == '+':
						upstreamS, upstreamE= sg-5000, sg
						downstreamS,downstreamE = eg, eg+5000
					elif str == '-':
						upstreamS, upstreamE= eg, eg+5000
						downstreamS,downstreamE = sg-5000, sg
					
					cUP = f'{chr}:{upstreamS}-{upstreamE}'
					cDW = f'{chr}:{downstreamS}-{downstreamE}'
					
					if g not in infogen:
						infogen[g]=[chr, sg, eg, str, sz, nex, ctype, cod, cUP, cDW]
					else:
						if sz>infogen[g][4]:
							infogen[g]=[chr, sg, eg, str, sz, nex, ctype, cod, cUP, cDW]
	
		rfile = file.readline()
	out = open(f'./outputs_files_processing/{nameout}.info.tsv', 'w')
	out.write('GENE\tCHR\tSTART\tEND\tSTR\tSIZE\tnEXONS\tONCOTYPE\tCODING\tcUP\tcDW\n')
	
	for g in infogen:
		info = ''
		for i in infogen[g]:
			info+=f'\t{i}'
		out.write(f'{g}{info}\n')


def menu2():
	os.system('clear')	
	print ("""
	PART II. RETRIVE DATA FROM UCSC_GB database

	Before to continue, please open the gene information files in the outputs folder.
	Check the Coding coordinates, Upstream and Downstream promoter coordinates, an them
	Copy the coordinates and downloaded the requiered files from UCSC Genome Browser.

	Files for Coding coordinates:
	- GeneInteraction
	- Homologous Missense Constraints
	- TCGA Gene Expression
	- Uniprot Variants

	Files for UPR and DPR:
	- CpGisland
	- DNaseSignal
	- Jaspar Transcription Factors
	- RecomAvg

	* for this files you should separate the files in two groups, one for UPR and one for DPR.
	The folders ./data/db contain the dws and ups folders to copy the downloaded files. 

	If everything is correct, press Enter to continue. Else interrupt the program and fix the issues.
	""")

	def menu3():
		print ("""

		The next steps depend of files downloaded 
		by using the coordinates for the coding, UPR, and DPR regions

		a. GeneInteraction
		b. HMC
		c. TCGA
		d. UNIPROT
		e. CpG Islands
		f. DNase Signal
		g. Jaspar TF
		h. Recombination Average
		i. Repetitive Elements
		""")
		useropt = input('Write the letter and type ENTER, example: f :')

		if useropt == 'a':
			geneinteraction()
			os.system('clear')
			menu3()

		### CODING REGION FILES
		if useropt == 'b':
			HMC()
			os.system('clear')
			menu3()

		if useropt == 'c':
			tcga()
			os.system('clear')
			menu3()

		if useropt == 'd':
			Uniprot()
			os.system('clear')
			menu3()

		if useropt == 'e':
			CpGisland()
			os.system('clear')
			menu3()

		if useropt == 'f':
			DNaseSignal()
			os.system('clear')
			menu3()

		if useropt == 'g':
			JasparTF()
			os.system('clear')
			menu3()

		if useropt == 'h':
			Recomv()
			os.system('clear')
			menu3()
		if useropt == 'i':
			REPs()
			os.system('clear')
			menu3()
			
	input()
	os.system('clear')
	menu3()
def menu1():
	input ("""
	Wellcome to the analysis CANCER-RELATED GENES based on the genome structural elements, 
	from coding and noncoding regions. Your list of genes should be a biological criteria, 
	in our testing excercise, we analyze three types of cancer. 

	This program, retrive significant information form the UCSC genomebrowser FILES, Those are
	downloaded from the database by using the "data integrator tool". 
	
	Please explore this database with an expert in human genome and genetics, it allows you to 
	used as the better way the information deposit in this repository. 

	Two parts are included in this program, the first one corresponds to the retrive of the 
	gene information based on a gene list (Your list), and the second one the retrive of information
	from several files at the UCSC_GB. Please read in detail the information showed next.

	Press ENTER to continue
	""")
	os.system('clear')
	print ("""
	
	PART I
	This part gets the gene information from a list of genes related to cancer, them add a oncogene 
	classification from the ONCOKB database (ONCOGENE, TSG, ONCOGENE_AND_TSG, UNKNOW)

	To run this steps you need 3 files, 
	File 1. The list of genes related to cancer (move to the folder ./data/glist/)
	File 2. The refseq NCBI genes downloaded from the UCSC_GB, refseq.txt file (move it to the folder ./data/db/)
	File 3. The Gene Classification File retrived from OncoKB, cancerGeneList_OncoKB.tsv file (move it to the folder ./data/db/)

	ACCORDING TO ABOVE INDICATIONS, PLEASE SELECT AN OPTION:

	a. Kill the process!! I need to download the files
	b. Get the gene information!! I have the files in the folders
	c. Continue with the PART II!!, This part was done
	""")
	useropt = input('Write an option and press ENTER: ')
	if useropt == 'a':
		print ('Explore the UCSC genome browser and get the information')
	elif useropt == 'b':
		os.system('mkdir ./outputs_files_processing')
		dicOncoKB = oncoKB()
		getgenes(dicOncoKB)
		input ('DONE! Now you can proceed to the PART II, Press ENTER to continue')
		menu2()
		os.system('clear')
	elif useropt == 'c':
		menu2()
	else:
		print ('It is not a correct option, Bye Bye')
	os.system('clear')
	
import sys, os
os.system('clear')
menu1()
#REPs()
