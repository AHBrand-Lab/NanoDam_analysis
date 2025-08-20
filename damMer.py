#!/usr/bin/env python3
'''
DamMer - DamID-seq analysis pipeline for Ubuntu single-node execution
Refactored from HPC/SLURM version for single Ubuntu server

#Parse_files_into_'damMer.py'-script:
dam=($(find . -type f -iname "*.fastq.gz" -and -iname "dam_*"))
exp=($(find . -type f -iname "*.fastq.gz" -and -iname "experiment_*"))
python3 damMer.py -e "${exp[@]}" -c "${dam[@]}" --cores 8
'''

import argparse
import os
import sys
import logging
import shutil
import gzip
import re
import errno
import subprocess
import shlex
import time
import multiprocessing
from concurrent.futures import ThreadPoolExecutor, as_completed
from difflib import SequenceMatcher

##-----------------##
##----Arguments----##
##-----------------##

def parse_args():
    '''Generate parser & define arguments'''
    parser = argparse.ArgumentParser(description="Wrapper script for damidseq_pipeline.")

    parser.add_argument(
        "-e", "--experiment",
        nargs = '*',
        type = str,
        required = True,
        help = "List of experimental '*.fastq.gz'-files for the Dam-fusion samples."
        )
    parser.add_argument(
        "-c", "--control",
        nargs = '*',
        type = str,
        required = True,
        help = "List of control '*.fastq.gz'-files for the Dam-only samples."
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
        "-i", "--index",
        type = str,
        default = None,
        help = "'bowtie2_build'-derived genome index."
        )
    parser.add_argument(
        "-g", "--gatcfrag",
        type = str,
        default = None,
        help = "'*.GATC.gff'-file listing coordinates of GATC-fragments."
        )
    parser.add_argument(
        "-b", "--bow2dir",
        type = str,
        default = "bowtie2",
        help = "Path to bowtie2 executables."
        )
    parser.add_argument(
        "-s", "--samdir",
        type = str,
        default = "samtools",
        help = "Path to samtools executables."
        )
    parser.add_argument(
        "-q", "--damidseq",
        type = str,
        default = "./damidseq_pipeline_vR.1.pl",
        help = "Path to damidseq_pipeline executable."
        )

    arguments = parser.parse_args()
    return arguments

##-----------------##
##----Functions----##
##-----------------##

def filing(allargs):
    '''Generate ''*.log'-file & save arguments'''

    global prefixq
    prefix = os.path.basename(dir)
    global logname
    logname = dir + '/' + prefix + ".log"
    sys.stdout.write("\t" + logname + "\n")
    logging.basicConfig(
        filename = logname,
        level = logging.DEBUG,
        format = '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
        )

    for arg in vars(allargs):
        logging.info('%s: %s', arg, getattr(allargs,arg))
    return(prefix)

def checkt(toolPath):
    '''Checking paths of used tools.'''

    tool = os.path.basename(toolPath)
    logging.info('Checking: ' + tool)
    sys.stdout.write('\t'+ tool + '\n')

    if os.path.exists(toolPath):
        tcho = toolPath
    else:
        tcho = ""

    if shutil.which(tool):
        tdet = shutil.which(tool)
    else:
        tdet = ""

    #Tester
    #sys.stdout.write('\nChosen dir: ' + tcho + '\n')
    #sys.stdout.write('\nDetected dir: ' + tdet + '\n')

    if tcho == tdet and tdet != "" and tcho != "":
        ##Chosen_&_detected_dirs_exist_and_are_similar

        logging.info(tool + ' checked: ' + tdet)
        tuse = tdet
        return tuse

    elif tcho != tdet and tdet != "" and tcho != "":
        ##Chosen_&_detected_dirs_exist_but_are_not_similar

        logging.warning('"' + tcho + '" not default installation: "' + tdet + '"')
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

        logging.info(tool + ' used: ' + tuse)
        sys.stdout.write(tool + ' used: ' + tuse + '\n')
        return tuse

    elif tcho != tdet and tdet != "" and tcho == "":
        ##Detected_but_not_chosen_dir_exist
        logging.warning('"' + toolPath + \
            '" not default installation: "' + tdet + '"')
        sys.stdout.write(toolPath + \
            '" not default installation: "' + tdet + '"\n')

        logging.warning('Not found: ' + toolPath)
        tuse = tdet
        logging.info(tool + ' used: ' + tuse)
        sys.stdout.write(tool + ' used: ' + tuse + '\n')
        return tuse

    elif tcho != tdet and tdet == "" and tcho != "":
        ##Chosen_but_not_detected_dir_exist
        tuse = tcho
        logging.info(tool + ' used: ' + tuse)
        sys.stdout.write(tool + ' used: ' + tuse + '\n')
        return tuse

    elif tcho =="" and tdet == "":
        ##Neither_chosen_nor_detected_dir_exists
        logging.error('Not found: ' + toolPath)
        logging.error('Not found: ' + tool)
        sys.exit('Error: Not found: ' + tool + \
            '\nUse python3 bow2map.py --help.\n')

def checki(indices):
    '''Check path and validity of bowtie2-indices.'''

    logging.info('Checking: ' + indices)
    sys.stdout.write('\t' + indices + '\n')

    #default = "/mnt/home1/brand/rk565/resources/bowtie2_BDGP6.ensembl/Ensembl_BDGP6_genome"
    suffices=['.1.bt2', '.2.bt2', '.3.bt2', '.4.bt2', '.rev.1.bt2', '.rev.2.bt2']
    for s in suffices:
        index = indices + s
        if not os.path.isfile(index):
            logging.error('Index missing: ' + index)
            sys.exit('Error: Index missing: ' + index + '\n')

    logging.info(os.path.basename(indices) + '-indices validated.')
    #sys.stdout.write(os.path.basename(indices) + '-indices validated.\n')

def binary_tester(fqFile):
    '''Test binary status of fastq-file.'''

    fqF = open(fqFile, 'rb')
    try:
        while True:
            block = fqF.read(1024)
            if b'\0' in block:
                return True
            if len(block) < 1024:
                break
    finally:
        fqF.close()

    return False

def checkf(fastq):
    '''Check path and validity of fastq-file.'''

    logging.info('Checking: ' + fastq)
    sys.stdout.write('\t'+ fastq + '\n')

    ##Check_path_of_fastq-file
    if os.path.isfile(fastq):
        logging.info('File exists: ' + fastq)
    else:
        logging.warning('File not found: ' + fastq)
        sys.stderr.write('WARNING: File not found: ' + fastq + \
            '\nUse python3 bow2map.py --help.\n')
        return

    ##Check_whether_fastq_is_compressed
    ##---------------------------------
    binary = binary_tester(fastq)
    logging.info(fastq + ' binary: ' + str(binary))

    ##Read_in_sample_of_first_200_lines
    ##---------------------------------
    if binary:
        try:
            with gzip.open(fastq, "r") as fq:
                header = [next(fq) for i in range(200)]
        except StopIteration:
            logging.warning('File has less than 200 lines.')
            sys.stderr.write('WARNING: File has less than 200 lines.\n')
            return

        header = [header[i].decode("utf-8") for i in range(200)]
    else:
        try:
            with open(fastq, "r") as fq:
                header = [next(fq) for i in range(200)]
        except StopIteration:
            logging.warning('File has less than 200 lines.')
            sys.stderr.write('WARNING: File has less than 200 lines.\n')
            return

    ##Check_beginning_of_every_fastq_entry
    ##------------------------------------
    j = 0
    while j < 200:
        if bool(re.compile('^@').search(header[j])):
            j += 4
            continue
        else:
            logging.warning('Read header not starting with "@". line: ' \
                + str(j) + ' in ' + fastq)
            sys.stderr.write('WARNING: Read header not starting with "@".\n \
                See: ' + logname + '\n')
            return

    logging.info("All lines start with '@'.")

    ##Check_sequence_for_DNA-bases_&_quality-scores
    ##---------------------------------------------
    k = 1
    while k < 200:
        if not re.compile('[^AGCTN]').search(header[k].replace('\n', '')):
            if len(header[k].replace('\n', '')) == len(header[k+2].replace('\n', '')):
                k += 4
                continue
            else:
                logging.warning('Length of sequence doesn\'t match quality \
                    value length. line: ' + str(k) + ' in ' + fastq)
                sys.stderr.write('WARNING: Length of sequence doesn\'t match quality \
                    value length.\nSee: ' + logname + '\n')
                k += 4
                continue
        else:
            logging.warning('Sequence contains non-\'GACT\'-letters. \
                line: ' + str(k) + ' in ' + fastq)
            sys.stderr.write('WARNING: Sequence contains non-\'GACT\'-letters.\n \
                See: ' + logname + '\n')
            k += 4

    logging.info(fastq + ' validated.')
    #sys.stdout.write(fastq + ' validated.\n')

    return(fastq)

def evalDir(path):
    '''Create actual path for dir.'''

    try:
        os.makedirs(path)
        return(path)
    except OSError as exception:
        if exception.errno != errno.EEXIST:
            raise

def matcher(strings):
    '''Identify common denominator string amongst filenames.'''

    strings = [
        re.compile(r'(.*/.*?)(\..*)+$').search(stri).group(1) \
        for stri in strings\
        ]

    match = os.path.basename(strings[0])
    for stri in strings[1:]:
        stri = os.path.basename(stri)
        res = SequenceMatcher(None, match, stri).find_longest_match(0, len(match), 0, len(stri))
        match = match[res.a: res.a + res.size]


    sys.stdout.write("\tPrefix: " + match + "\n")
    return(match)

def execute_cmd(cmd, cwd=None):
    '''Execute command directly without SLURM.'''
    
    sys.stdout.write(f"\tExecuting: {cmd[:100]}{'...' if len(cmd) > 100 else ''}\n")
    logging.info(f'Executing command: {cmd}')
    
    try:
        result = subprocess.run(
            shlex.split(cmd),
            shell = False,
            cwd = cwd,
            capture_output = True,
            text = True,
            check = True
        )
        logging.info(f'Command completed successfully: {cmd}')
        return result
    except subprocess.CalledProcessError as e:
        logging.error(f'Command failed: {cmd}')
        logging.error(f'Error output: {e.stderr}')
        sys.exit(f"Command failed: {cmd}\nError: {e.stderr}\n")
    except Exception as e:
        logging.error(f'Unexpected error executing command: {cmd}')
        logging.error(f'Error: {str(e)}')
        sys.exit(f"Unexpected error executing command: {cmd}\nError: {str(e)}\n")

def copy_files_parallel(file_pairs, max_workers=None):
    '''Copy files in parallel using ThreadPoolExecutor.'''
    
    def copy_file_pair(src_exp, src_ctrl, dest_dir):
        '''Copy both experimental and control files to destination.'''
        try:
            shutil.copy2(src_exp, dest_dir)
            shutil.copy2(src_ctrl, dest_dir)
            return f"Copied {os.path.basename(src_exp)} and {os.path.basename(src_ctrl)} to {dest_dir}"
        except Exception as e:
            return f"Error copying files to {dest_dir}: {str(e)}"
    
    if max_workers is None:
        max_workers = min(len(file_pairs), multiprocessing.cpu_count())
    
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_pair = {
            executor.submit(copy_file_pair, exp, ctrl, dest): (exp, ctrl, dest) 
            for exp, ctrl, dest in file_pairs
        }
        
        for future in as_completed(future_to_pair):
            exp, ctrl, dest = future_to_pair[future]
            try:
                result = future.result()
                sys.stdout.write(f"\t{result}\n")
            except Exception as e:
                sys.stderr.write(f"Error copying files for {dest}: {str(e)}\n")
                raise

def run_damidseq_parallel(commands, max_workers=None):
    '''Run damidseq_pipeline commands in parallel.'''
    
    if max_workers is None:
        max_workers = min(len(commands), multiprocessing.cpu_count())
    
    sys.stdout.write(f"\tRunning {len(commands)} damidseq jobs with {max_workers} parallel workers\n")
    
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_cmd = {
            executor.submit(execute_cmd, cmd, cwd): (cmd, cwd) 
            for cmd, cwd in commands
        }
        
        for future in as_completed(future_to_cmd):
            cmd, cwd = future_to_cmd[future]
            try:
                result = future.result()
                sys.stdout.write(f"\tCompleted: {os.path.basename(cwd)}\n")
            except Exception as e:
                sys.stderr.write(f"Error in damidseq for {cwd}: {str(e)}\n")
                raise

##---------------------##
##----Main_workflow----##
##---------------------##

def main():
    args = parse_args()

    ##Set_global_variable_'dir'
    ##-------------------------
    global dir
    dir = os.path.dirname(os.path.abspath(args.experiment[0]))

    ##Set_variable_for_index_directory
    ##--------------------------------
    '''In absence of specified 'defaults', 'index' needs to be provided.'''
    if args.index == None:
        # Updated paths for single-node Ubuntu setup
        inDir = "./resources"
        if args.defaults == "dm6":
            args.index = os.path.join(inDir, "bowtie2_BDGP6.ensembl", "Ensembl_BDGP6_genome")
            args.gatcfrag = os.path.join(inDir, "Ensembl_BDGP6.GATC.mod.gff")
        elif args.defaults == "mm10":
            args.index = os.path.join(inDir, "bowtie2_GRCm38.ensembl", "bowtie2_GRCm38.ensembl")
            args.gatcfrag = os.path.join(inDir, "bowtie2_GRCm38.ensembl", "Mus_musculus.GRCm38.dna.primary_assembly.GATC.gff")
        else:
            sys.exit('Unsupported species: --defaults=[dm6/mm10].\n')

    ##Generate_&_initiate_logfile
    ##---------------------------
    sys.stdout.write('\n>Logfile\n')
    preOut = filing(args)

    ##Checking_indices_&_executables
    ##------------------------------
    sys.stdout.write('\n>Checking executables\n')
    bowuse = checkt(args.bow2dir)
    samuse = checkt(args.samdir)
    damuse = checkt(args.damidseq)
    sys.stdout.write('\n>Checking indices\n')
    checki(args.index)

    ##Checking_all_fastq-files
    ##------------------------
    sys.stdout.write("\n>Checking '*.fastq.gz'-files\n")
    exps = list()
    for f in args.experiment:
        fckd = checkf(f)
        if fckd is not None:
            exps.append(fckd)

    expsPre = matcher(exps)
    #expsPre = re.compile('_|\.').sub('', expsPre)

    ctrls = list()
    for c in args.control:
        cckd = checkf(c)
        if cckd is not None:
            ctrls.append(cckd)

    ctrlsPre = matcher(ctrls)
    #ctrlsPre = re.compile('_|\.').sub('', ctrlsPre)

    ##Create_WDs_&_copy_*.fastq.gz-files
    ##----------------------------------
    sys.stdout.write('\n>Create directories & copy files\n')
    dirs = list()
    file_pairs = list()
    
    for e in exps:
        eb = os.path.basename(e)
        eb = re.compile(r'\..*\..*|\..*').sub('', eb)

        for d in ctrls:
            db = os.path.basename(d)
            db = re.compile(r'\..*\..*|\..*').sub('', db)

            dirName = os.path.join(dir, eb + "-vs-" + db)
            sys.stdout.write('\t' + eb + '-vs-' + db + '/\n')
            evalDir(dirName)
            dirs.append(dirName)
            
            # Add file pair for parallel copying
            file_pairs.append((e, d, dirName))

    ##Copy_files_in_parallel
    ##----------------------
    sys.stdout.write('\n>Copying files in parallel\n')
    copy_files_parallel(file_pairs, max_workers=args.cores)
    sys.stdout.write('\tAll files copied.\n')

    ##Run_damid_for_all_combinations
    ##------------------------------
    sys.stdout.write("\n>Initialize damidseq_pipeline_vR.1 in all directories\n")
    commands = list()
    
    for cwd in dirs:
        sys.stdout.write('\t' + os.path.basename(cwd) + '\n')
        fs = [f for f in os.listdir(cwd) if os.path.isfile(os.path.join(cwd, f))]
        dam = [f for f in fs if re.search(ctrlsPre, f)]
        exp = [f for f in fs if re.search(expsPre, f)]

        if not dam or not exp:
            sys.stderr.write(f"Warning: Missing files in {cwd}\n")
            continue

        ##'damid'_command
        dsq = (f"{damuse} --bins=300 "
               f"--gatc_frag_file={args.gatcfrag} "
               f"--bowtie2_genome_dir={args.index} "
               f"--samtools_path={os.path.dirname(samuse)}/ "
               f"--bowtie2_path={os.path.dirname(bowuse)}/ "
               f"--dam={os.path.join(cwd, dam[0])} "
               f"{os.path.join(cwd, exp[0])}")
        
        commands.append((dsq, cwd))

    ##Execute_all_damidseq_jobs_in_parallel
    ##-------------------------------------
    sys.stdout.write('\n>Running damidseq pipeline jobs in parallel\n')
    run_damidseq_parallel(commands, max_workers=args.cores)
    sys.stdout.write('\nAll damidseq jobs completed successfully.\n')

if __name__ == '__main__':
    main()
