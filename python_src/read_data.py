import subprocess
import glob
import numpy as np
import os

def system_call(cmd,live_output=False):
    with subprocess.Popen(cmd.split(" "),stdout=subprocess.PIPE,stderr=subprocess.PIPE) as proc:
        if live_output:
            for line in proc.stdout:
                print(str(line,'utf-8').rstrip('\n')) #Note that for example pip's progress bar is not displayed
        out,err = proc.communicate()
    #If errors, raise an exception
    if proc.returncode!=0:
        err = str(err,'utf-8')
        raise RuntimeError(err)
    out = str(out,'utf-8').rstrip('\n')
    return out

def read_dat_files(path,ttype):
    tau_crit=[]
    tau_crit_err=[]
    nabla=[]
    nabla_err=[]
    dat_files=sorted(glob.glob(f"{path}/data_*_*{ttype}*.dat"))
    if not os.path.exists(path) or len(dat_files)<=1:
        raise ValueError("Path not found/not enough data files")
    boundaries=[]

    for file in dat_files:
        boundary=file.split(f"{path}")[1].split("_")[1]
        boundaries.append(int(boundary))
    boundaries=sorted(boundaries)
    repeats=None 
    threads=None
    invalid_points=[]
    for boundary in boundaries: 
        file=next(iter(glob.glob(f"{path}/data_{boundary}_*{ttype}*.dat")))

        #Do bunch of stupid things to get the repeats and threads
        grep=system_call(f"grep -Po repeat=\\d+ {file}")
        if repeats and repeats!=int(grep.split("=")[1]):
            print("Warning: repeats differ between files, check the files. If this is intentional this can be ignored\n\
           This was noticed for {file}")

        repeats=int(grep.split("=")[1])

        grep=system_call(f"grep -Po threads=\\d+ {file}")
        if threads and threads!=int(grep.split("=")[1]):
            print(f"Warning: threads differ between files, check the files. If this is intentional this can be ignored\n\
            This was noticed for {file}")
        threads=int(grep.split("=")[1])
        boundary=file.split("_")[1] #the boundary should be in the filename
        #The actual data
        data=np.loadtxt(file)
        if data[0][2]==np.inf: #remove ones with inf error for some reason, this has happened before.
            invalid_points.append(boundary)
            continue
        tau_crit.append(data[0][0]) #0 
        tau_crit_err.append(data[0][2]) #2
        
        nabla.append(data[0][1])  
        nabla_err.append(data[0][3]) #2
    for to_be_removed in invalid_points: #too lazy to think of a nicer way, wont matter much anyway
        print(boundaries,to_be_removed,invalid_points)
        boundaries.remove(int(to_be_removed))
    return tau_crit,tau_crit_err,nabla,nabla_err,repeats,threads,boundaries

