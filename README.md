# SimBT - BioTransformer 대사 예측 도구

BioTransformer 기반 대사 예측 도구의 개발 및 빌드 가이드입니다.

---

## 프로젝트 구조

```
SimBT/
├── main.py                  # 진입점 스크립트 (exe 실행 시 호출)
├── SimBT.spec               # PyInstaller 빌드 설정
├── requirements.txt         # Python 패키지 의존성
├── README.md                # 이 문서 (개발 가이드)
│
├── SimBT/                   # Python 소스 코드
│   ├── __init__.py
│   └── Sim_BT/
│       ├── __init__.py
│       ├── metsim_bt.py     # BioTransformer 실행 핵심 모듈
│       └── hcd.py           # EPA HCD API 연동 모듈
│
├── biotransformer/          # BioTransformer 관련 파일
│   ├── BioTransformer3.0_20230525.jar
│   ├── config.json
│   ├── btkb/                # BioTransformer 지식베이스
│   └── supportfiles/        # 지원 파일
│
├── jre/                     # 번들된 Java Runtime Environment
│   └── jdk8u472-b08-jre/
│
├── build/                   # PyInstaller 빌드 임시 파일 (삭제 가능)
└── dist/                    # 빌드 결과물 (배포용)
    └── SimBT/
        ├── SimBT.exe
        ├── README.md        # 사용자용 매뉴얼
        └── _internal/
```

---

## 환경 설정

### 1. 필수 요구사항

- Python 3.10 이상
- Windows 10/11 64비트

### 2. Python 패키지 설치

```cmd
pip install -r requirements.txt
```

**requirements.txt 내용:**
```
numpy
pandas
rdkit
requests
pyinstaller
```

### 3. BioTransformer 설정

**3-1. JAR 파일 다운로드**

BioTransformer 3.0 JAR 파일을 다운로드합니다:
- 공식 사이트: https://biotransformer.ca/

**3-2. 파일 배치**

다운로드한 파일들을 `biotransformer/` 폴더에 배치:

```
biotransformer/
├── BioTransformer3.0_20230525.jar    # JAR 파일
├── config.json                        # 설정 파일
├── btkb/                              # 지식베이스 폴더
└── supportfiles/                      # 지원 파일 폴더
```

> **중요**: JAR 파일명이 다르면 `metsim_bt.py`의 `jar_filename` 기본값을 수정하세요.

### 4. JRE 설정

**4-1. JRE 다운로드**

Adoptium OpenJDK 8 JRE를 다운로드합니다:
- https://adoptium.net/temurin/releases/?version=8&os=windows&arch=x64&package=jre

**4-2. 압축 해제 및 배치**

```
jre/
└── jdk8u472-b08-jre/    # 압축 해제한 JRE 폴더
    ├── bin/
    │   └── java.exe
    ├── lib/
    └── ...
```

---

## 개발 실행 (빌드 없이 테스트)

```cmd
cd C:\Users\csh\Desktop\SimBT
python main.py
```

또는 명령줄 옵션 사용:

```cmd
python main.py -s "CCO" -n "Ethanol" -o test.json
```

---

## exe 빌드

### 빌드 명령

```cmd
cd C:\Users\csh\Desktop\SimBT
python -m PyInstaller SimBT.spec --noconfirm
```

### 빌드 결과

```
dist/SimBT/
├── SimBT.exe
├── README.md
└── _internal/
    ├── biotransformer/
    ├── jre/
    └── (Python 라이브러리들)
```

### 배포

`dist/SimBT/` 폴더 전체를 압축하여 배포합니다.

---

## 주요 코드 설명

### metsim_bt.py 핵심 함수

| 함수 | 설명 |
|------|------|
| `get_base_path()` | exe/스크립트 실행 위치 감지 |
| `find_java_executable()` | 번들된 JRE 또는 시스템 Java 찾기 |
| `get_default_paths()` | 기본 경로 반환 (btrans_dir, tmp_filepath, java_path) |
| `btrans_metsim_subprocess()` | BioTransformer 실행 및 결과 파싱 |
| `recursive_gen_list()` | 대사체 세대 관계 재귀 탐색 |
| `run_biotransformer_single()` | 단일 화학물질 처리 (간편 API) |
| `run_biotransformer_batch()` | 배치 처리 (간편 API) |

### 경로 자동 감지

```python
# exe 실행 시: _internal 폴더에서 리소스 찾음
# 스크립트 실행 시: 프로젝트 루트에서 리소스 찾음
def get_base_path():
    if getattr(sys, 'frozen', False):
        # PyInstaller exe
        if hasattr(sys, '_MEIPASS'):
            return sys._MEIPASS
        else:
            exe_dir = os.path.dirname(sys.executable)
            internal_dir = os.path.join(exe_dir, '_internal')
            if os.path.exists(internal_dir):
                return internal_dir
            return exe_dir
    else:
        # 일반 Python 스크립트
        return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
```

---

## 사용법 요약

### 대화형 모드
```cmd
SimBT.exe
```

### 단일 화학물질
```cmd
SimBT.exe -s "SMILES" -n "이름" -o output.json
```

### 배치 처리
```cmd
SimBT.exe -b input.json -o output.json
```

**입력 JSON 형식:**
```json
[
  {"smiles": "CCO", "chem_name": "Ethanol", "casrn": "64-17-5"},
  {"smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(O)=O", "chem_name": "Ibuprofen"}
]
```

---

## 문제 해결

### JAR 파일명이 다른 경우

`metsim_bt.py`에서 기본값 수정:

```python
jar_filename = 'BioTransformer3.0_20230525.jar'  # 실제 파일명으로 변경
```

### JRE를 찾지 못하는 경우

`jre/` 폴더 구조 확인:
```
jre/
└── (JRE폴더명)/
    └── bin/
        └── java.exe    # 이 파일이 존재해야 함
```

### config.json 오류

BioTransformer 원본 폴더에서 다음 파일/폴더를 모두 복사했는지 확인:
- `config.json`
- `btkb/`
- `supportfiles/`

---

## 라이선스

- BioTransformer: https://biotransformer.ca/
- RDKit: BSD License
