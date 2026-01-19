
import os
import sys
import subprocess
import numpy as np
import pandas as pd
import urllib.request, urllib.parse, json
import time
import tempfile
from rdkit import Chem
import datetime
import platform
import glob as glob_module
#import multiprocess as mp
from itertools import compress
import pprint
from .hcd import metsim_hcd_out


def get_base_path():
    """exe 실행 시 또는 스크립트 실행 시 기본 경로 반환"""
    if getattr(sys, 'frozen', False):
        # PyInstaller로 패키징된 exe 실행 시
        # _MEIPASS는 PyInstaller가 임시로 풀어놓는 경로 (--onefile 모드)
        # --onedir 모드에서는 _internal 폴더에 데이터가 있음
        if hasattr(sys, '_MEIPASS'):
            return sys._MEIPASS
        else:
            # _internal 폴더 확인
            exe_dir = os.path.dirname(sys.executable)
            internal_dir = os.path.join(exe_dir, '_internal')
            if os.path.exists(internal_dir):
                return internal_dir
            return exe_dir
    else:
        # 일반 Python 스크립트 실행 시
        return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def find_java_executable(base_path=None):
    """번들된 JRE 또는 시스템 Java 경로 찾기"""
    if base_path is None:
        base_path = get_base_path()

    # 번들된 JRE에서 java.exe 찾기
    jre_path = os.path.join(base_path, 'jre')
    if os.path.exists(jre_path):
        # jre 폴더 내에서 java.exe 검색 (하위 폴더 포함)
        for root, dirs, files in os.walk(jre_path):
            if 'java.exe' in files:
                return os.path.join(root, 'java.exe')
            elif 'java' in files:  # Linux/Mac
                return os.path.join(root, 'java')

    # 시스템 Java 사용
    return 'java'


def get_default_paths():
    """운영체제와 실행 환경에 따라 기본 경로 반환"""
    base_path = get_base_path()

    return {
        'btrans_dir': os.path.join(base_path, 'biotransformer'),
        'tmp_filepath': os.path.join(base_path, 'bt_tmpfiles'),
        'java_path': find_java_executable(base_path)
    }



def metsim_metadata_full(metsim_out = [], fnam = None, metsim_cache = None):
    
    if len(metsim_out) > 0:
        if metsim_cache != None:
            #Supplement metadata via serial HCD query through individual input chemicals, precursors, successors/metabolites for a full metsim dataset
            for i in range(len(metsim_out)): # i = number of input chemicals
                if metsim_out[i]['input']['inchikey'] != None:
                        continue
                if metsim_out[i]['input']['smiles'] not in [cache_item['smiles'] for cache_item in metsim_cache]:
                    metsim_out[i]['input'] = metsim_hcd_out(smiles = metsim_out[i]['input']['smiles'],
                                                            casrn = metsim_out[i]['input']['casrn'],
                                                            dtxsid = metsim_out[i]['input']['dtxsid'],
                                                            chem_name = metsim_out[i]['input']['chem_name'])
                    metsim_cache.append(metsim_out[i]['input'])
                    print('Input query added to metadata cache...')
                else:
                    print('Input SMILES found in cached results. Inserting into dictionary...')
                    metsim_out[i]['input'] = metsim_cache[[idx for idx in range(len(metsim_cache)) if metsim_cache[idx]['smiles'] == metsim_out[i]['input']['smiles']][0]]
                for j in range(len(metsim_out[i]['output'])): # j = number of unique precursors
                    if 'likelihood' in list(metsim_out[i]['output'][j]['precursor'].keys()):
                        if metsim_out[i]['output'][j]['precursor']['smiles'] not in [cache_item['smiles'] for cache_item in metsim_cache]:
                            metsim_out[i]['output'][j]['precursor'] = metsim_hcd_out(smiles = metsim_out[i]['output'][j]['precursor']['smiles'],
                                                                                     casrn = metsim_out[i]['output'][j]['precursor']['casrn'],
                                                                                     dtxsid = metsim_out[i]['output'][j]['precursor']['dtxsid'],
                                                                                     chem_name = metsim_out[i]['output'][j]['precursor']['chem_name'],
                                                                                     likely = metsim_out[i]['output'][j]['precursor']['likelihood'])
                            metsim_cache.append(metsim_out[i]['output'][j]['precursor'])
                            print('Precursor query added to metadata cache...')
                        else:
                            print('Precursor SMILES found in cached results. Inserting into dictionary...')
                            metsim_out[i]['output'][j]['precursor'] = metsim_cache[[idx for idx in range(len(metsim_cache)) if metsim_cache[idx]['smiles'] == metsim_out[i]['output'][j]['precursor']['smiles']][0]]
                    else:
                        if metsim_out[i]['output'][j]['precursor']['smiles'] not in [cache_item['smiles'] for cache_item in metsim_cache]:
                            metsim_out[i]['output'][j]['precursor'] = metsim_hcd_out(smiles = metsim_out[i]['output'][j]['precursor']['smiles'],
                                                                                     casrn = metsim_out[i]['output'][j]['precursor']['casrn'],
                                                                                     dtxsid = metsim_out[i]['output'][j]['precursor']['dtxsid'],
                                                                                     chem_name = metsim_out[i]['output'][j]['precursor']['chem_name'])
                            metsim_cache.append(metsim_out[i]['output'][j]['precursor'])
                            print('Precursor query added to metadata cache...')
                        else:
                            print('Precursor SMILES found in cached results. Inserting into dictionary...')
                            metsim_out[i]['output'][j]['precursor'] = metsim_cache[[idx for idx in range(len(metsim_cache)) if metsim_cache[idx]['smiles'] == metsim_out[i]['output'][j]['precursor']['smiles']][0]]
                    for k in range(len(metsim_out[i]['output'][j]['successors'])): # k = number of metabolites per precursor
                        if 'likelihood' in list(metsim_out[i]['output'][j]['successors'][k]['metabolite'].keys()):
                            if metsim_out[i]['output'][j]['successors'][k]['metabolite']['smiles'] not in [cache_item['smiles'] for cache_item in metsim_cache]:
                                metsim_out[i]['output'][j]['successors'][k]['metabolite'] = metsim_hcd_out(smiles = metsim_out[i]['output'][j]['successors'][k]['metabolite']['smiles'],
                                                                                                           casrn = metsim_out[i]['output'][j]['successors'][k]['metabolite']['casrn'],
                                                                                                           dtxsid = metsim_out[i]['output'][j]['successors'][k]['metabolite']['dtxsid'],
                                                                                                           chem_name = metsim_out[i]['output'][j]['successors'][k]['metabolite']['chem_name'],
                                                                                                           likely = metsim_out[i]['output'][j]['successors'][k]['metabolite']['likelihood'])
                                metsim_cache.append(metsim_out[i]['output'][j]['successors'][k]['metabolite'])
                                print('Successor metabolite query added to metadata cache...')
                            else:
                                print('Successor metabolite SMILES found in cached results. Inserting into dictionary...')
                                metsim_out[i]['output'][j]['successors'][k]['metabolite'] = metsim_cache[[idx for idx in range(len(metsim_cache)) if metsim_cache[idx]['smiles'] == metsim_out[i]['output'][j]['successors'][k]['metabolite']['smiles']][0]] 
                        else:
                            if metsim_out[i]['output'][j]['successors'][k]['metabolite']['smiles'] not in [cache_item['smiles'] for cache_item in metsim_cache]:
                                metsim_out[i]['output'][j]['successors'][k]['metabolite'] = metsim_hcd_out(smiles = metsim_out[i]['output'][j]['successors'][k]['metabolite']['smiles'],
                                                                                                           casrn = metsim_out[i]['output'][j]['successors'][k]['metabolite']['casrn'],
                                                                                                           dtxsid = metsim_out[i]['output'][j]['successors'][k]['metabolite']['dtxsid'],
                                                                                                           chem_name = metsim_out[i]['output'][j]['successors'][k]['metabolite']['chem_name'])
                                metsim_cache.append(metsim_out[i]['output'][j]['successors'][k]['metabolite'])
                                print('Successor metabolite query added to metadata cache...')
                            else:
                                print('Successor metabolite SMILES found in cached results. Inserting into dictionary...')
                                metsim_out[i]['output'][j]['successors'][k]['metabolite'] = metsim_cache[[idx for idx in range(len(metsim_cache)) if metsim_cache[idx]['smiles'] == metsim_out[i]['output'][j]['successors'][k]['metabolite']['smiles']][0]] 
                        print('input: '+str(i+1)+'/'+str(len(metsim_out))+' precursor: '+str(j+1)+'/'+str(len(metsim_out[i]['output']))+' metabolite: '+str(k+1)+'/'+str(len(metsim_out[i]['output'][j]['successors'])))
                if fnam != None:
                    json.dump(metsim_out, open(fnam,'w'))
        else:
            return metsim_metadata_full(metsim_out = metsim_out, fnam = fnam, metsim_cache = [])
    else:
        raise('Please supply a metsim dataset (list of dictionaries)')
    # print(metsim_out)
    return metsim_out    
    
#for generational tracking of output:
def recursive_gen_list(input_df = None,
                       parent_list = [],
                       successor_list = None,
                       out_list = [],
                       gen = 1):
    
    """
    Takes input dataframe derived from BioTransformer output CSV file for a given parent chemical, and recursively searches through the output Metabolite IDs 
    and Precursor IDs in the dataframe to correlate precursor-metabolite relationships across metabolic generations. Outputs a list of generationally-tracked 
    metabolites from the parent chemical and its precursors.
    
    Args:
        input_df: input dataframe (dataframe, required) derived from pandas read_csv of filename output from BioTransformer (btrans_metsim_subprocess output tuple, index 2 is CSV output filename)
        successor_list: Metabolite ID column values from the parent BioTransformer output CSV (list, optional)
        parent_list: Empty by default, previous generation's successor_list becomes the parent_list in later recursions until recursion is complete (i.e., empty successor_list) (list, optional)
        
    Returns:
        out_list: list of precursor-successor relationships for the parent chemical of interest in metsim hierarchical format.
        
    """
    
    
    
    if type(input_df) == 'NoneType':
        raise('Please include BioTransformer output csv dataframe as input_df.')
    successor_dict = {}
    for i in parent_list.index:
        if pd.isna(parent_list[i]):
            successor_df = input_df.loc[pd.isna(input_df['Precursor ID']),:]
            successor_list = successor_df['Metabolite ID']
            print(str(len(successor_list))+' Successors found for parent chemical')
        else:
            successor_df = input_df.loc[input_df['Precursor ID'] == parent_list[i],:]
            successor_list = successor_df['Metabolite ID']
        if len(successor_list) > 0:

            successor_dict = {'precursor': {'smiles': successor_df['Precursor SMILES'].unique()[0],
                                        'inchikey': None,
                                        'casrn': None,
                                        'hcd_smiles': None,
                                        'dtxsid': None,
                                        'chem_name': None
                                       },
                          'successors': [{'enzyme': successor_df.loc[j,'Enzyme(s)'].split('\n'),
                                          'mechanism': successor_df.loc[j,'Reaction'],
                                          'generation': gen,
                                          'metabolite': {'smiles': successor_df.loc[j,'SMILES'],
                                                         'inchikey': None,
                                                         'casrn': None,
                                                         'hcd_smiles': None,
                                                         'dtxsid': None,
                                                         'chem_name': None
                                                        }
                                       } for j in successor_df.index]
                             }
            if pd.notna(parent_list[i]):
                print(str(len(successor_df))+' successors found for gen '+str(gen)+' precursor '+parent_list[i])
            if successor_dict['precursor']['smiles'] in [out_list[j]['precursor']['smiles'] for j in range(len(out_list))]:
                print('Precursor-successor relationship already recorded, skipping to next precursor.')
            else:
                out_list = out_list+[successor_dict]
                print('dict added to out_list for index '+str(i))
                #check for more generations:
                for k in successor_list.index:
                    print('starting recursion on successor index '+str(k))
                    out_list = recursive_gen_list(input_df = input_df,
                                                  parent_list = pd.Series(successor_list[k]),
                                                  successor_list = [],
                                                  out_list = out_list,
                                                  gen = gen+1)
                    print('recursion complete for successor index '+str(k))
            return out_list
        else:
            print('No successors for gen '+str(gen)+' precursor '+parent_list[i]+', moving to next gen 1 precursor.')
            gen = 1
            return out_list


# Function 3: BioTransformer 3.0 Human Phase I + Phase II Metsim.
def btrans_metsim_subprocess(btrans_dir = None,
                             models = ['ecbased','cyp450','phaseII'],
                             cyp_mode = 1,
                             cycles = [1,2,1],
                             smiles = None,
                             casrn = None,
                             del_tmp = False,
                             dtxsid = None,
                             chem_name = None,
                             idx = None,
                             multi_proc = False,
                             java_path = None,
                             tmp_filepath = None,
                             jar_filename = 'BioTransformer3.0_20230525.jar'):
    
    '''
    
    Simulates human metabolism using BioTransformer via "subprocess" package virtual command line interface and Java command line inputs. Produces CSV output files in a ".\\tmpfiles" folder 
    Default settings are those from the 2024 MetSim manuscript (4 generations, 1 cycle Enzyme-Commission Based mixed Phase I & Phase II/"ecbased" + 2 cycles Phase I/"cyp450" + 1 cycle of Phase II/"phaseII" models, respectively).
    
    Args:
        btrans_dir (str, required): file path leading to the BioTransformer3.0Jar directory
        models (list of str, optional): List of models in the sequence they will be run. Default is ['ecbased','cyp450','phaseII']
        cyp_mode (int, optional): "Cyp450" model execution mode. 1 uses CypReact as default engine (default), 2 uses CyProduct engine (prone to crashes as of June 2022), 3 is combined engine (CypReact+CyProduct engines)
        cycles (list of int, optional) List of integer number of metabolism cycles each model will execute in the order they are defined in "models" parameter. Default is [1,2,1] to indicate 1 cycle of "ecbased", 2 cycles of "cyp450", and 1 cycle of "phaseII"
        smiles (str, required): SMILES string corresponding to parent chemical. Default None
        casrn (str, optional): Chemical Abstracts Services Registry Number (CASRN), if known. Default None
        del_tmp (True/False, optional): Delete Tempfiles to free up storage after they are processed through recursive_gen_list. Default False
        dtxsid (str, optional): EPA Distributed Structure Searchable Toxicity Database (DSSTox) Substance Identifier (DSTXSID) for parent chemical, if known. Default None 
        chem_name (str, optional): Preferred chemical name of parent, if known. Default None
        idx (int, optional): Dummy index (default None). Only needed if feeding this function into a "multiprocess" function call to parallel process multiple parent chemicals with metsim_bt
        multi_proc (True/False, optional): If using multiprocessing to ensure that "idx" parameter gets stored in output tuple. Default False

    Returns: 
         output: Tuple of Dummy index (for parallel processing), Dictionary of precursor and successor SMILES, CASRN, DTXSID, InChIKey as supplemented by HCD (or RDKit for InChIKey) and filename (if del_tmp = False).

    '''

# Need to determine how to implement recursion with multiprocessing...

    # 기본 경로 설정
    default_paths = get_default_paths()
    if btrans_dir is None:
        btrans_dir = default_paths['btrans_dir']
    if java_path is None:
        java_path = default_paths['java_path']
    if tmp_filepath is None:
        tmp_filepath = default_paths['tmp_filepath']

    #set up initial dictionary outputs:
    btrans_dict = {'datetime': str(datetime.datetime.now().strftime('%Y-%m-%d_%Hh%Mm%Ss')),
                   'software': 'BioTransformer',
                   'version': 3.0,
                   'params':{'depth': sum([cycles[i] if ('allHuman' != models[i]) and ('superbio' != models[i]) else 4 for i in range(len(cycles))]),
                             'organism': 'Human',
                             'site_of_metabolism': False,
                             'model': [str(cycles[i])+'x '+models[i] for i in range(len(models))]
                            }
                  }
    btrans_dict['input'] = {'smiles': smiles,
                            'inchikey': None,
                            'casrn': casrn,
                            'hcd_smiles': None,
                            'dtxsid': dtxsid,
                            'chem_name': chem_name
                           }

    # 현재 작업 디렉토리 저장 (나중에 복원)
    original_cwd = os.getcwd()

    # BioTransformer 디렉토리로 이동
    if os.path.exists(btrans_dir):
        os.chdir(btrans_dir)
    else:
        raise FileNotFoundError(f"BioTransformer directory not found: {btrans_dir}")

    # 임시 파일 폴더 생성
    if not os.path.exists(tmp_filepath):
        os.makedirs(tmp_filepath)

    if pd.notna(smiles): #check that we have a SMILES string input
        # JAR 파일 경로 구성
        jar_path = os.path.join(btrans_dir, jar_filename)
        if not os.path.exists(jar_path):
            raise FileNotFoundError(f"BioTransformer JAR file not found: {jar_path}")

        #Begin constructing BioTransformer input command string:
        btrans_cmd = f'"{java_path}" -jar "{jar_filename}" -k pred '
        #incorporate model parameters into command string:
        if len(models) == 1:
            btrans_model = '-b "'+models[0]+'" '
            if cycles[0] > 1:
                btrans_model = btrans_model+'-s '+str(cycles[0])
        else:
            btrans_model = '-q "'
            for i in range(len(models)):
                if i < len(models)-1:
                    btrans_model = btrans_model+models[i]+':'+str(cycles[i])+';'
                else:
                    btrans_model = btrans_model+models[i]+':'+str(cycles[i])+'" '
        btrans_cmd = btrans_cmd+btrans_model+' -cm '+str(cyp_mode)+' ' #specify cyp_mode with later versions of BioTransformer
        # btrans_cmd = btrans_cmd+btrans_model+' ' #no cyp_mode in input command for original 2019 relase of BioTransformer
        #create temporary file to store BioTransformer output:
        if dtxsid != None:
            print('Generating output tempfile for index '+str(idx)+', DTXSID: '+str(dtxsid)+'...')
            fnum, fnam = tempfile.mkstemp(dir = tmp_filepath,
                                          prefix = 'btrans_out_'+dtxsid+'_',
                                          suffix = '.csv')
        else:
            try:
                print('Generating output tempfile for index '+str(idx)+', InChIKey: '+Chem.inchi.MolToInchiKey(Chem.MolFromSmiles(smiles))+'...')
                fnum, fnam = tempfile.mkstemp(dir = tmp_filepath,
                                              prefix = 'btrans_out_'+Chem.inchi.MolToInchiKey(Chem.MolFromSmiles(smiles))+'_',
                                              suffix = '.csv')
            except:
                print('Generating output tempfile for index '+str(idx)+', SMILES: '+smiles+'...')
                fnum, fnam = tempfile.mkstemp(dir = tmp_filepath,
                                          prefix = 'btrans_out_',
                                          suffix = '.csv')

        #Finish constructing input command using the tempfile name:
        btrans_fnam = os.path.join(tmp_filepath, os.path.basename(fnam))
        #insert input smiles string and output csv tempfile name:
        btrans_cmd = btrans_cmd + '-ismi "'+smiles+'" -ocsv "'+btrans_fnam+'"' #use Daylight SMILES input
        # btrans_cmd = btrans_cmd + '-isdf "'+smiles+'" -ocsv "'+btrans_fnam+'"'
        print(btrans_cmd)
        #Run BioTransformer with subprocess and the appropriate input command string:
        print('beginning metsim for index #'+str(idx)+'...')
        btrans_out = subprocess.run(btrans_cmd,
                                    shell=True,
                                    stdout=subprocess.PIPE) 
        
        #Preallocate data frame and read tempfile output if BioTransformer ran successfully:
        btrans_out_df = pd.DataFrame()
        if btrans_out.stderr == None:
            try:
                btrans_out_df = pd.read_csv(fnam)
            except:
                pass
        else:
            print('error, check stdout')
            print(btrans_out.stdout.decode())
            
        btrans_dict['output'] = []
        if multi_proc == False:
            #Process metabolism data (if it exists for the given smiles):
            if os.path.getsize(fnam) > 0:
                input_df = pd.read_csv(fnam)
                parent_list = input_df['Precursor ID']
                parent_list = parent_list.drop_duplicates()
                btrans_dict['output'] = recursive_gen_list(input_df = input_df,
                                                           parent_list = parent_list,
                                                           successor_list = [],
                                                           out_list = [],
                                                           gen = 1)
            else: #Valid SMILES given, no metabolites produced:
                print('No metabolites produced for index #'+str(i))
                btrans_dict['output'] = [{'precursor': btrans_dict['input'],
                                          'successors': [{'enzyme': [],
                                                          'mechanism': None,
                                                          'generation': None,
                                                          'metabolite': {'smiles': None,
                                                                         'inchikey': None,
                                                                         'casrn': None,
                                                                         'hcd_smiles': None,
                                                                         'dtxsid': None,
                                                                         'chem_name': None
                                                                        }
                                                        }]
                                        }]
        else:
            #Need to determine how to multiprocess recursion, until then, store input parameters and output structure.
            btrans_dict['output'] = [{'precursor': btrans_dict['input'],
                                      'successors': [{'enzyme': [],
                                                      'mechanism': None,
                                                      'generation': None,
                                                      'metabolite': {'smiles': None,
                                                                     'inchikey': None,
                                                                     'casrn': None,
                                                                     'hcd_smiles': None,
                                                                     'dtxsid': None,
                                                                     'chem_name': None
                                                                    }
                                                    }]
                                    }]
        #close temporary output file. Will delete if del_tempfile function input is set to True.
        os.close(fnum)
        if del_tmp == True:
            os.remove(fnam)
    else:
        print('No SMILES string provided for index #'+str(idx)+".")
        #This list returns if no metabolites are formed/BioTransformer fails.
        btrans_dict['output'] = [{'precursor': {'smiles': None,
                                                'inchikey': None,
                                                'casrn': None,
                                                'hcd_smiles': None,
                                                'dtxsid': None,
                                                'chem_name': None
                                               },
                                  'successors': [{'enzyme': [],
                                                  'mechanism': None,
                                                  'generation': None,
                                                  'metabolite': {'smiles': None,
                                                                 'inchikey': None,
                                                                 'casrn': None,
                                                                 'hcd_smiles': None,
                                                                 'dtxsid': None,
                                                                 'chem_name': None
                                                                }
                                                }]
                                }]
        btrans_dict['input'] = {'smiles': None,
                                'inchikey': None,
                                'casrn': None,
                                'hcd_smiles': None,
                                'dtxsid': None,
                                'chem_name': None
                               }
    print('MetSim complete for index '+str(idx)+'.')

    # 원래 작업 디렉토리로 복원
    os.chdir(original_cwd)

    if del_tmp == False:
        #until figuring out how to implement recursive metabolite search with multiprocessing, return filename for separate analysis function.
        return (idx, btrans_dict, fnam)
    else:
        return (idx, btrans_dict, None)


def run_biotransformer_single(
    smiles: str,
    btrans_dir: str = None,
    casrn: str = None,
    dtxsid: str = None,
    chem_name: str = None,
    models: list = ['ecbased', 'cyp450', 'phaseII'],
    cycles: list = [1, 2, 1],
    cyp_mode: int = 1,
    del_tmp: bool = True,
    output_file: str = None,
    jar_filename: str = 'BioTransformer3.0_20230525.jar'
) -> dict:
    """
    단일 화학물질에 대해 BioTransformer 대사 예측 실행

    Args:
        smiles (str): 입력 화학물질의 SMILES 문자열
        btrans_dir (str, optional): BioTransformer JAR 파일이 있는 디렉토리 경로
        casrn (str, optional): CAS 등록 번호
        dtxsid (str, optional): EPA DTXSID
        chem_name (str, optional): 화학물질 이름
        models (list): 사용할 모델 목록 (기본값: ['ecbased', 'cyp450', 'phaseII'])
        cycles (list): 각 모델의 사이클 수 (기본값: [1, 2, 1])
        cyp_mode (int): CYP450 모델 실행 모드 (1=CypReact, 2=CyProduct, 3=Combined)
        del_tmp (bool): 임시 파일 삭제 여부 (기본값: True)
        output_file (str, optional): 결과를 저장할 JSON 파일 경로
        jar_filename (str): BioTransformer JAR 파일명

    Returns:
        dict: MetSim 표준 JSON 형태의 결과
    """
    idx, result, _ = btrans_metsim_subprocess(
        btrans_dir=btrans_dir,
        models=models,
        cyp_mode=cyp_mode,
        cycles=cycles,
        smiles=smiles,
        casrn=casrn,
        dtxsid=dtxsid,
        chem_name=chem_name,
        del_tmp=del_tmp,
        idx=0,
        multi_proc=False,
        jar_filename=jar_filename
    )

    if output_file:
        with open(output_file, 'w', encoding='utf-8') as f:
            json.dump([result], f, indent=2, ensure_ascii=False)
        print(f"Result saved to {output_file}")

    return result


def run_biotransformer_batch(
    chemicals: list,
    btrans_dir: str = None,
    models: list = ['ecbased', 'cyp450', 'phaseII'],
    cycles: list = [1, 2, 1],
    cyp_mode: int = 1,
    del_tmp: bool = True,
    output_file: str = None,
    jar_filename: str = 'BioTransformer3.0_20230525.jar'
) -> list:
    """
    여러 화학물질에 대해 BioTransformer 대사 예측 실행

    Args:
        chemicals (list): 화학물질 정보 리스트
            [{'smiles': ..., 'casrn': ..., 'dtxsid': ..., 'chem_name': ...}, ...]
        btrans_dir (str, optional): BioTransformer JAR 파일이 있는 디렉토리 경로
        models (list): 사용할 모델 목록
        cycles (list): 각 모델의 사이클 수
        cyp_mode (int): CYP450 모델 실행 모드
        del_tmp (bool): 임시 파일 삭제 여부
        output_file (str, optional): 결과를 저장할 JSON 파일 경로
        jar_filename (str): BioTransformer JAR 파일명

    Returns:
        list: MetSim 표준 JSON 형태의 결과 리스트
    """
    results = []

    for idx, chem in enumerate(chemicals):
        smiles = chem.get('smiles')
        casrn = chem.get('casrn')
        dtxsid = chem.get('dtxsid')
        chem_name = chem.get('chem_name')

        print(f"\nProcessing {idx + 1}/{len(chemicals)}: {chem_name or smiles}")

        _, result, _ = btrans_metsim_subprocess(
            btrans_dir=btrans_dir,
            models=models,
            cyp_mode=cyp_mode,
            cycles=cycles,
            smiles=smiles,
            casrn=casrn,
            dtxsid=dtxsid,
            chem_name=chem_name,
            del_tmp=del_tmp,
            idx=idx,
            multi_proc=False,
            jar_filename=jar_filename
        )

        results.append(result)

        # 중간 저장 (진행 중 파일 손실 방지)
        if output_file:
            with open(output_file, 'w', encoding='utf-8') as f:
                json.dump(results, f, indent=2, ensure_ascii=False)

    print(f"\nBatch processing complete. {len(results)} chemicals processed.")

    if output_file:
        print(f"Results saved to {output_file}")

    return results

