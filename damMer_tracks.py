#!/usr/bin/env python3

import argparse
import os
import sys
import re
import shlex
import time
import shutil
import subprocess
import multiprocessing
from concurrent.futures import ThreadPoolExecutor, as_completed
from difflib import SequenceMatcher

##-----------------##
##----Arguments----##
##-----------------##

def parse_args():
    '''Generate parser & define arguments'''
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "-r", "--repos",
        nargs = '*',
        type = str,
        required = True,
        help = "List of repositories (i.e., directories)."
        )
    parser.add_argument(
        "-d", "--defaults",
        type = str,
        default = "dm6",
        help = "Load defaults for species of interest."
        )
    parser.add_argument(
        "--cores",
        type = int,
        default = multiprocessing.cpu_count(),
        help = "Number of CPU cores to use for parallel processing."
        )
    parser.add_argument(
        "-o", "--out",
        type = str,
        required = True,
        help = "Directory for output."
        )
    parser.add_argument(
        "-p", "--exppre",
        type = str,
        required = True,
        help = "Common string in experimental samples."
        )
    parser.add_argument(
        "-c", "--ctrlpre",
        type = str,
        required = True,
        help = "Common string in control Dam-samples."
        )
    parser.add_argument(
        "-l", "--chrSize",
        type = str,
        default = None,
        help = "List of chromsome sizes."
        )
    parser.add_argument(
        "-m", "--macs2",
        type = str,
        default = "macs2",
        help = "Path to 'MACS2'."
        )
    parser.add_argument(
        "-n", "--quantile",
        type = str,
        default = "./quantile_norm_bedgraph.pl",
        help = "Path to 'quantile_norm_bedgraph.pl'."
        )
    parser.add_argument(
        "-a", "--average",
        type = str,
        default = "./average_tracks.pl",
        help = "Path to 'average_tracks.pl'."
        )
    parser.add_argument(
        "-b", "--bgToBw",
        type = str,
        default = "bedGraphToBigWig",
        help = "Path to 'bedGraphToBigWig'."
    )

    arguments = parser.parse_args()
    return arguments

##-----------------##
##----Functions----##
##-----------------##

def checkt(toolPath):
    '''Checking paths of used tools.'''
    tool = os.path.basename(toolPath)
    #logging.info('Checking: ' + tool)
    sys.stdout.write('\tChecking: '+ tool + '\n')

    if os.path.exists(toolPath):
        tcho = toolPath
    else:
        tcho = ""

    if shutil.which(tool):
        tdet = shutil.which(tool)
    else:
        tdet = ""

    if tcho == tdet and tdet != "" and tcho != "":
        ##Chosen_&_detected_dirs_exist_and_are_similar

        #logging.info(tool + ' checked: ' + tdet)
        tuse = tdet
        return tuse

    elif tcho != tdet and tdet != "" and tcho != "":
        ##Chosen_&_detected_dirs_exist_but_are_not_similar

        #logging.warning('"' + tcho + '" not default installation: "' + tdet + '"')
        sys.stdout.write(tcho + '" not default installation: "' + tdet + '"\n')

        while True:
            desc = input('Use: [1 - ' + tcho + '] or [2 - ' + tdet + ']?\n')
            if desc == "1" or desc == tcho:
                tuse = tcho
                break
            elif desc == "2" or desc == tdet:
                tuse = tdet
                break
            else:
                sys.stdout.write('\nNot a valid choice.\n')
                continue

        #logging.info(tool + ' used: ' + tuse)
        sys.stdout.write(tool + ' used: ' + tuse + '\n')
        return tuse

    elif tcho != tdet and tdet != "" and tcho == "":
        ##Detected_but_not_chosen_dir_exist
        #logging.warning('"' + toolPath + \
        #   '" not default installation: "' + tdet + '"')
        sys.stdout.write(toolPath + \
            '" not default installation: "' + tdet + '"\n')

        #logging.warning('Not found: ' + toolPath)
        tuse = tdet
        #logging.info(tool + ' used: ' + tuse)
        sys.stdout.write(tool + ' used: ' + tuse + '\n')
        return tuse

    elif tcho != tdet and tdet == "" and tcho != "":
        ##Chosen_but_not_detected_dir_exist
        tuse = tcho
        #logging.info(tool + ' used: ' + tuse)
        sys.stdout.write(tool + ' used: ' + tuse + '\n')
        return tuse

    elif tcho =="" and tdet == "":
        ##Neither_chosen_nor_detected_dir_exists
        #logging.error('Not found: ' + toolPath)
        #logging.error('Not found: ' + tool)
        sys.exit('Error: Not found: ' + tool + \
            '\nUse python3 bow2map.py --help.\n')

def checkSl(dirLS, regex):
    '''
    Check presence of files with regex
    containting names in parsed set of dirs.
    '''

    fir = dict()
    for fIN in dirLS:
        fir[fIN] = False

    sys.stdout.write('\tWaiting for cluster.\n')
    rist = True
    while rist == True:
        for slIN in [k for k,v in fir.items() if v == False]:
            fir[slIN] = any(
                r == True \
                    for r in [True\
                            if re.compile(regex).search(f) \
                            else False \
                                for f in os.listdir(slIN)\
                            ]\
                )
            if not all(value == True for value in fir.values()):
                #time.sleep(1)
                continue
            else:
                rist = False
                sys.stdout.write('\tAll files present.\n')
                break

def execute_cmd(cmd, cwd=None):
    '''Execute command directly without SLURM.'''
    
    sys.stdout.write(f"\tExecuting: {cmd[:80]}{'...' if len(cmd) > 80 else ''}\n")
    
    try:
        result = subprocess.run(
            shlex.split(cmd),
            shell = False,
            cwd = cwd,
            capture_output = True,
            text = True,
            check = True
        )
        return result
    except subprocess.CalledProcessError as e:
        sys.stderr.write(f"Command failed: {cmd}\nError: {e.stderr}\n")
        sys.exit(f"Command failed: {cmd}\nError: {e.stderr}\n")
    except Exception as e:
        sys.stderr.write(f"Unexpected error executing command: {cmd}\nError: {str(e)}\n")
        sys.exit(f"Unexpected error executing command: {cmd}\nError: {str(e)}\n")

def evalDir(path):
    try:
        os.makedirs(path)
        return(path)
    except OSError as exception:
        if exception.errno != errno.EEXIST:
            raise

def createDir(ori,out,suf,files):
    '''Create dir & copy '*.bedgraph'-files.'''

    dirName = evalDir(os.path.join(ori, str(out + suf)))
    sys.stdout.write("\n>Copy '*.bedgraph'-files to " + dirName + '\n')
    for f in files:
        sys.stdout.write('\t' + os.path.basename(f) + '\n')
        shutil.copy2(f, dirName)

    return(dirName)

def run_parallel_commands(commands, max_workers=None):
    '''Run commands in parallel using ThreadPoolExecutor.'''
    
    if max_workers is None:
        max_workers = min(len(commands), multiprocessing.cpu_count())
    
    if len(commands) == 1:
        # Single command, execute directly
        cmd, cwd = commands[0]
        return execute_cmd(cmd, cwd)
    
    sys.stdout.write(f"\tRunning {len(commands)} commands with {max_workers} parallel workers\n")
    
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_cmd = {
            executor.submit(execute_cmd, cmd, cwd): (cmd, cwd) 
            for cmd, cwd in commands
        }
        
        results = []
        for future in as_completed(future_to_cmd):
            cmd, cwd = future_to_cmd[future]
            try:
                result = future.result()
                results.append(result)
                sys.stdout.write(f"\tCompleted: {cmd.split()[0]}\n")
            except Exception as e:
                sys.stderr.write(f"Error in command {cmd}: {str(e)}\n")
                raise
        
        return results

def readlines_reverse(filename):
    '''Retrieve individual lines from file end.'''

    with open(filename) as qfile:
        qfile.seek(os.SEEK_SET, os.SEEK_END)
        position = qfile.tell()
        line = ''
        while position >= 0:
            qfile.seek(position)
            next_char = qfile.read(1)
            if next_char == "\n":
                yield line[::-1]
                line = ''
            else:
                line += next_char
            position -= 1
        yield line[::-1]

def screener(f):
    '''Check for 'All done.' in all 'slurm-*'-files.'''

    i = 0
    for qline in readlines_reverse(f):
        if re.compile(r'.*All\s+done\..*').search(qline):
            return(True)
        else:
            i += 1
            if i <=3:
                continue
            else:
                return(False)

def extractor(path):
    pat = re.compile(r'.*Reading\sdata\sfiles.*')
    rec = re.compile(r'.*Using\s(.+?)\sas.*')

    tr = False
    sh = 0
    sams = dict()
    with open(path, 'r') as slIn:
        for lNr, l in enumerate(slIn,1):
            #print(str(l.split(" ")))
            if tr == True and sh in [0,1]:
                sam = l.split('\t')
                sams[sam[0]]=sam[1]
                sh += 1
                continue
            if tr == True and sh == 2:
                dam = rec.search(l).group(1)
                break
            if pat.search(l):
                tr = True

    pres = dict()
    for k,v in sams.items():
        pre = re.compile(r'^(.+?)(\..*)+').search(os.path.basename(v)).group(1)
        pres[k]=pre

    return(pres,dam)

def renamer(curDIR, ctrlpre, exppre):
    '''Rename output files of damidseq_pipeline_vR.1.'''

    ##Identify_slurm-file
    ##-------------------
    sl = [
        f for f in os.listdir() \
        if re.compile(r'^slurm-.*\.out', re.IGNORECASE).search(f)
        ][0]
    #sys.stdout.write('\tslurm file:\t' + sl + '\n')

    ##Extract_info_from_slurm-file
    ##----------------------------
    fs, dam = extractor(os.path.join(curDIR,sl))
    # for k,v in fs.items():
    #     if k == dam:
    #         sys.stdout.write('\tDam:\t' + k + '\t' + v + '\n')
    #     else:
    #         sys.stdout.write('\tPro:\t' + k + '\t' + v + '\n')

    ##Rename_'dam-ext300.bam'-file
    ##----------------------------
    damFile = [
        f for f in os.listdir() \
        if re.search(dam, f, re.IGNORECASE) \
            and re.compile('.*-ext300.bam').search(f) \
        ][0]
    #sys.stdout.write('\tdamFile:\t' + damFile + '\n')
    damNew = str(curDIR + '/' + fs[dam] + ".ext300.bam")
    if re.search(ctrlpre, fs[dam], re.IGNORECASE):
        os.rename(
            str(curDIR + '/' + damFile),
            damNew
            )

    ##Rename 'dam-DamOnly.gatc.bedgraph'
    ##----------------------------------
    damOnlyFile = [
        f for f in os.listdir() \
        if re.search(dam, f, re.IGNORECASE) \
            and re.compile('.*-DamOnly.gatc.bedgraph').search(f) \
        ][0]
    #sys.stdout.write('\tdamOnlyFile:\t' + damOnlyFile + '\n')
    damOnlyNew = str(curDIR + '/' + fs[dam] + ".DamOnly.gatc.bedgraph")
    if re.search(ctrlpre, fs[dam], re.IGNORECASE):
        os.rename(
            str(curDIR + '/' + damOnlyFile),
            damOnlyNew
            )

    ##Rename_'exp-ext300.bam'-file
    ##----------------------------
    expFile = [
        f for f in os.listdir() \
        if not re.search(dam,f, re.IGNORECASE) \
            and re.compile('.*-ext300.bam').search(f)
        ][0]
    #sys.stdout.write('\texpFile:\t' + expFile + '\n')
    expFilePre = (
                re
                .compile('^(.*)-ext300(\..*)+', re.IGNORECASE)
                .search(expFile)
                .group(1)
                )
    #sys.stdout.write('\texpFilePre:\t' + expFilePre + '\n')
    expNew = str(curDIR + '/' + fs[expFilePre] + ".ext300.bam")
    if re.search(exppre, fs[expFilePre], re.IGNORECASE):
        os.rename(
            str(curDIR + '/' + expFile),
            expNew
            )

    ##Rename_bedgraph-file
    ##--------------------
    bGF = [
        f for f in os.listdir() \
        if re.compile('^.*-vs-.*\.gatc\.bedgraph').search(f)
        ][0]
    #sys.stdout.write('\tbGF:\t' + bGF + '\n')
    nbGF = str(curDIR + '/' + fs[expFilePre] + '-vs-' + fs[dam] + ".gatc.bedgraph")
    os.rename(
        str(curDIR + '/' + bGF),
        nbGF
        )

    ##Rename_slurm-_&_pipeline-file
    ##-----------------------------
    date = time.strftime("%Y%m%d", time.localtime())
    os.rename(
        str(curDIR + '/' + sl),
        str(curDIR + '/' + date + '_' + re.sub('(\..*)$', '', sl) + '.log')
        )
    pi = [
        f for f in os.listdir() \
        if re.compile('^pipeline.*').search(f)
        ][0]
    #sys.stdout.write('\tpi:\t' + pi + '\n')
    os.rename(
        str(curDIR + '/' + pi),
        str(curDIR + '/' + date + '_pipeline_' + re.sub('(\..*)$', '', sl) + '.log')
        )

    return(nbGF, damOnlyNew, damNew, expNew)

def peakCalling(macs2,genomeSize,ctrl,*trt):
    '''Function to call peaks via macs2.'''

    pkc = macs2 + \
        " callpeak" + \
        " --format BAM" + \
        " --gsize " + str(genomeSize) + \
        " --keep-dup all" + \
        " --bw " + str(300) + \
        " --qvalue " + str(0.05) + \
        " --mfold " + str(5) + \
           " " + str(50) + \
        " --broad"

    if trt:
        pkc = pkc + \
        " --treatment " + str(trt[0]) + \
        " --control " + ctrl + \
        " --name " + re.sub('\.ext300\.bam$', '', os.path.basename(str(trt[0]))) + \
        "-vs-" + re.sub('\.ext300\.bam$', '', os.path.basename(ctrl))
    else:
        pkc = pkc + \
        " --treatment " + str(ctrl) + \
        " --name " + re.sub('\.ext300\.bam$', '', os.path.basename(ctrl))

    return(pkc)

def quantNorm(ori, dir, quant):
    '''
    Perform Quantile normalization on provided set of *.bedgraph files.
    'quantile_norm_bedgraph.pl'-script erases all trailing 'chr'-indicator.
    '''

    sys.stdout.write("\n>Quantile normalization - '*.gatc.bedgraph' files\n")
    os.chdir(dir)
    fs = [f for f in os.listdir() if re.compile('.*\.gatc\.bedgraph').search(f)]

    if not fs:
        sys.stderr.write("Warning: No .gatc.bedgraph files found for quantile normalization\n")
        os.chdir(ori)
        return

    qna = f"perl {quant} {' '.join(fs)}"
    execute_cmd(qna, cwd=dir)

    os.chdir(ori)

def average(ori, dir, aver):
    '''Average provided *.bedgraph files per GATC fragment.'''

    sys.stdout.write("\n>Averaging - '*.quant.norm.bedgraph' files\n")
    os.chdir(dir)
    qGFs = [f for f in os.listdir() if re.compile('.*quant\.norm\.bedgraph').search(f)]

    if not qGFs:
        sys.stderr.write("Warning: No .quant.norm.bedgraph files found for averaging\n")
        os.chdir(ori)
        return

    avg = f"perl {aver} {' '.join(qGFs)}"
    execute_cmd(avg, cwd=dir)

    os.chdir(ori)

def bwer(ori, dir, chroms, bGTBW, max_workers=None):
    '''Convert all '*.quant.norm.*' files into *.bw format.'''

    sys.stdout.write("\n>Convert '*.quant.norm.*'-files into '*.bw'\n")
    os.chdir(dir)
    qnGFs = [f for f in os.listdir() if re.compile('.*\.quant\.norm.*').search(f)]

    if not qnGFs:
        sys.stderr.write("Warning: No .quant.norm files found for bigwig conversion\n")
        os.chdir(ori)
        return

    commands = []
    for qnGF in qnGFs:
        bw = f"{bGTBW} {qnGF} {chroms} {qnGF}.bw"
        commands.append((bw, dir))

    run_parallel_commands(commands, max_workers)
    os.chdir(ori)

##---------------------##
##----Main_workflow----##
##---------------------##

def main():
    args = parse_args()
    oriDIR = os.getcwd()

    ##Tester----------------------------------------------------------------------------
    # for arg in vars(args):
    #     sys.stdout.write('{arg}:\t{value}\n'.format(arg=arg,value=getattr(args,arg)))
    # sys.stdout.write('ctrlpre:\t' + args.ctrlpre + '\texppre:\t' + args.exppre + '\n')
    ##----------------------------------------------------------------------------------

    ##Calculate_genomeSize
    ##--------------------
    if args.chrSize == None:
        # Updated paths for single-node Ubuntu setup
        inDir = "./resources"
        if args.defaults == "dm6":
            args.chrSize = os.path.join(inDir, "dm6.chrom.sizes.mod")
        elif args.defaults == "mm10":
            args.chrSize = os.path.join(inDir, "mm10.chrom.sizes")
        else:
            sys.exit('Unsupported species: --defaults=[dm6/mm10].\n')

    with open(args.chrSize, 'r') as inFile:
        genSize = sum(int(l.split()[1]) for l in inFile)
    sys.stdout.write('\n>Checking defaults\n')
    sys.stdout.write(
        '\tSpecies:\t' + args.defaults + '\n'\
        '\tGenomesize:\t' + str(genSize) + '\n'
        )

    ##Checking_executables
    ##--------------------
    sys.stdout.write('\n>Checking executables\n')
    qnause = checkt(args.quantile)
    avguse = checkt(args.average)
    macuse = checkt(args.macs2)
    bwuse = checkt(args.bgToBw)

    ##Check_presence_of_'slurm-.*\.out'-files
    ##---------------------------------------
    ##Note:Alternative_is_to_check_for_bedgraph-file_presence
    ##Note:Alternative_is_to_search_for_slurm-file_by_jobIDs
    sys.stdout.write("\n>Checking presence of 'slurm-.*\.out'-files\n")
    checkSl(args.repos, '^slurm-.*\.out')

    ##Check_end_of_job_via_'slurm-*'-files
    ##------------------------------------
    ##Note:alternative_is_to_check_for_last_coord_bedgraph-file/length
    sys.stdout.write("\n>Check complete 'slurm-.*\.out'-files\n")
    nov = dict()
    for fIN in args.repos:
        sl = [f for f in os.listdir(fIN) if re.compile('^slurm-.*\.out').search(f)][0]
        nov[os.path.join(fIN,sl)] = False

    sys.stdout.write('\tWaiting for jobs finishing.\n')
    rast = True
    while rast == True:
        for el in [k for k,v in nov.items() if v == False]:
            nov[el] = screener(el)
            if not all(value == True for value in nov.values()):
                #time.sleep(1)
                continue
            else:
                rast = False
                sys.stdout.write('\tAll jobs finished.\n')
                break

    ##Rename_files_in_individual_dirs_&_initiate_peakcalling
    ##------------------------------------------------------
    sys.stdout.write('\n>Rename files & initiate peak calling\n')
    bGFs = list()
    damONs = list()
    peak_commands = list()
    
    for el in args.repos:
        absDIR = os.path.abspath(el)
        os.chdir(absDIR)
        sys.stdout.write('\t' + absDIR + '\n')

        nbGF, damOnlyNew, damNew, expNew = renamer(absDIR, args.ctrlpre, args.exppre)
        bGFs.append(nbGF)
        damONs.append(damOnlyNew)

        ##Create_peak_calling_commands
        ##---------------------------
        pcc = peakCalling(macuse, genSize, damNew, expNew)
        pccDO = peakCalling(macuse, genSize, damNew)
        
        peak_commands.append((pcc, absDIR))
        peak_commands.append((pccDO, absDIR))

        os.chdir(oriDIR)

    ##Execute_peak_calling_jobs_in_parallel
    ##-------------------------------------
    sys.stdout.write("\n>Running peak calling jobs in parallel\n")
    run_parallel_commands(peak_commands, max_workers=args.cores)

    ##Deduplicate_damONs
    ##------------------
    subDic = dict()
    subSet = set()
    for el in damONs:
        subDic[el] = os.path.basename(el)
        subSet.add(os.path.basename(el))

    subDONs = list()
    for setEL in subSet:
        subDONs.append([k for k,v in subDic.items() if v == setEL][0])

    ##Create_dirs_&_copy_bedgraph-files
    ##---------------------------------
    damONDIR = createDir(oriDIR,args.out,"_DamOnly_tracks",subDONs)
    bGFDIR = createDir(oriDIR,args.out,"_tracks", bGFs)

    ##Process_'*.bedgraph'_files
    ##--------------------------
    ##Quantile_normalize_all_bGFs
    quantNorm(oriDIR, bGFDIR, qnause)
    ##Average_all_normalized_bGFs
    average(oriDIR, bGFDIR, avguse)
    ##Convert_*.bedgraph_files_into_*.bw
    bwer(oriDIR, bGFDIR, args.chrSize, bwuse, max_workers=args.cores)

    ##Process_DamOnly_'*.bedgraph'_files
    ##-----------------------------------
    ##Quantile_normalize_all_DamOnlyNew_files
    quantNorm(oriDIR, damONDIR, qnause)
    ##Average_all_normalized_damONs
    average(oriDIR, damONDIR, avguse)
    ##Convert_*.bedgraph_files_into_*.bw
    bwer(oriDIR, damONDIR, args.chrSize, bwuse, max_workers=args.cores)

    sys.stdout.write('\nAll done.\n')

if __name__ == '__main__':
    main()
