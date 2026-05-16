
def joinfiles():
    genes = os.listdir('./outputs_files_processing')
    for i in genes:
        if 'gene_' in i:
            print (i)

    key = input('Write the keyword that defines the output files, e.g. G, P, H, M, X: ')
    genelist = f'./outputs_files_processing/gene_{key}_list.info.tsv'
    diccod, dicups, dicdws = {},{},{}
    file = open(genelist)
    rfile = file.readline()
    label = rfile.strip()# these are the labels of this file to add to the others
    rfile = file.readline()
    while rfile!= '':
        l = rfile.split()
        allinfo = rfile.strip()
        coding = l[-3]
        ups = l[-2]
        dws = l[-1]
        diccod[coding] = allinfo# due to all files having tabular format, I only need to join
        dicups[ups] = ''
        dicdws[dws] = ''
        rfile = file.readline()
    
    C_coding, C_ups, C_dws = label,'',''#Column's name
    files = os.listdir('./outputs_files_processing')
    for f in files:
        #print (f)
        column = f.split('_')[2].split('.')[0]
        if f"coding_{key}" in f:
            C_coding += f'\tC_{column}'
            if 'tcga' in f:
                C_coding += f'C_Tissues\tC_MaxExp\tC_nTransExp'# Adjust to tcga with three columns
            file = open(f'./outputs_files_processing/{f}')
            rfile = file.readline()
            while rfile != '':
                pst = rfile.split()[0]
                info = rfile.strip().replace(pst, '')
                diccod[pst] += info# again, due to it being tabular I only need to join
                rfile = file.readline()

        elif f"ups_{key}" in f:
            C_ups += f'\tU_{column}'
            if 'Reps' in f:
                C_ups = C_ups.replace(f'\tU_{column}','')### IF IT DID NOT WORK, LEAVE AS IT IS
                C_ups += f'\tU_AluS\tU_AluJ\tU_AluY\tU_MIR\tU_L1\tU_L2\tU_Simple_repeat'# Adjust to rep with seven columns
            file = open(f'./outputs_files_processing/{f}')
            rfile = file.readline()
            while rfile != '':
                pst = rfile.split()[0]
                info = rfile.strip().replace(pst, '')
                dicups[pst] += info# again, due to it being tabular I only need to join
                rfile = file.readline()

        elif f"dws_{key}" in f:
            C_dws += f'\tD_{column}'
            if 'Reps' in f:
                C_dws = C_dws.replace(f'\tD_{column}','')### IF IT DID NOT WORK, LEAVE AS IT IS
                C_dws += f'\tD_AluS\tD_AluJ\tD_AluY\tD_MIR\tD_L1\tD_L2\tD_Simple_repeat'# Adjust to rep with seven columns
            file = open(f'./outputs_files_processing/{f}')
            rfile = file.readline()
            while rfile != '':
                pst = rfile.split()[0]
                info = rfile.strip().replace(pst, '')
                dicdws[pst] += info# again, due to it being tabular I only need to join
                rfile = file.readline()

    out = open(f'./outputs_matrix2join/{key}_joindata.tsv', 'w')
    labels = C_coding+C_ups+C_dws
    out.write(f'{labels}\n')
    for i in diccod:
        upsP = diccod[i].split()[9]
        dwsP = diccod[i].split()[10]
        info = diccod[i]+dicups[upsP]+dicdws[dwsP]
        out.write(f'{info}\n')


import os
os.system('mkdir ./outputs_matrix2join')
joinfiles()
print ("""
check the outputs files in ./outputs_matrix2join, 
if all is right, you can concatenate manually those files
in a new one called data_matrix.csv. it will be used for the
ML analysis, therefore you can adjust this matrix with
additional annotations as you want """)
