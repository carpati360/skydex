"""Download Gaia DR4 per-visit radial velocities for the three stars tested in rvtest.py."""
import os,subprocess
os.makedirs("data/rv",exist_ok=True)
for i in("2052128918706818944","2223973442129066112","6262626680572363648"):
    subprocess.run(["curl","-s","-m","150","-o",f"data/rv/{i}.vot",f"https://gea.esac.esa.int/data-server/data?RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&ID=Gaia+DR4+{i}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable"])
