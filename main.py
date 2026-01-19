"""
SimBT - BioTransformer 대사 예측 도구
=====================================
화학물질의 SMILES를 입력받아 BioTransformer를 통해 대사체를 예측하고 JSON으로 출력합니다.
"""

import sys
import os
import json
import argparse

# exe 실행 시 올바른 경로 설정
if getattr(sys, 'frozen', False):
    # PyInstaller로 패키징된 경우
    BASE_DIR = os.path.dirname(sys.executable)
    sys.path.insert(0, BASE_DIR)
else:
    # 일반 Python 실행
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))

from SimBT.Sim_BT.metsim_bt import run_biotransformer_single, run_biotransformer_batch


def print_banner():
    """프로그램 배너 출력"""
    print("=" * 60)
    print("  SimBT - BioTransformer Metabolism Prediction Tool")
    print("  Version 1.0")
    print("=" * 60)
    print()


def interactive_mode():
    """대화형 모드로 실행"""
    print_banner()
    print("대화형 모드로 실행합니다.\n")

    while True:
        print("-" * 40)
        smiles = input("SMILES 입력 (종료: q): ").strip()

        if smiles.lower() == 'q':
            print("프로그램을 종료합니다.")
            break

        if not smiles:
            print("SMILES를 입력해주세요.\n")
            continue

        # 추가 정보 입력 (선택사항)
        chem_name = input("화학물질 이름 (선택, Enter로 건너뛰기): ").strip() or None
        casrn = input("CAS 번호 (선택, Enter로 건너뛰기): ").strip() or None
        dtxsid = input("DTXSID (선택, Enter로 건너뛰기): ").strip() or None

        # 출력 파일명
        default_output = f"result_{smiles[:10].replace('/', '_').replace('\\', '_')}.json"
        output_file = input(f"출력 파일명 (기본: {default_output}): ").strip() or default_output

        print("\n대사 예측을 시작합니다...\n")

        try:
            result = run_biotransformer_single(
                smiles=smiles,
                chem_name=chem_name,
                casrn=casrn,
                dtxsid=dtxsid,
                output_file=output_file
            )

            print("\n예측 완료!")
            print(f"결과가 '{output_file}'에 저장되었습니다.")

            # 간단한 요약 출력
            if result.get('output'):
                total_metabolites = sum(len(out.get('successors', [])) for out in result['output'])
                print(f"예측된 대사체 수: {total_metabolites}")

        except Exception as e:
            print(f"\n오류 발생: {e}")
            print("SMILES 형식이 올바른지 확인해주세요.")

        print()


def batch_mode(input_file: str, output_file: str):
    """배치 모드로 실행"""
    print_banner()
    print(f"배치 모드로 실행합니다.")
    print(f"입력 파일: {input_file}")
    print(f"출력 파일: {output_file}\n")

    if not os.path.exists(input_file):
        print(f"오류: 입력 파일을 찾을 수 없습니다: {input_file}")
        sys.exit(1)

    try:
        with open(input_file, 'r', encoding='utf-8') as f:
            chemicals = json.load(f)

        if not isinstance(chemicals, list):
            chemicals = [chemicals]

        print(f"총 {len(chemicals)}개의 화학물질을 처리합니다.\n")

        results = run_biotransformer_batch(
            chemicals=chemicals,
            output_file=output_file
        )

        print(f"\n모든 처리가 완료되었습니다.")
        print(f"결과가 '{output_file}'에 저장되었습니다.")

    except json.JSONDecodeError as e:
        print(f"오류: 입력 파일의 JSON 형식이 올바르지 않습니다: {e}")
        sys.exit(1)
    except Exception as e:
        print(f"오류 발생: {e}")
        sys.exit(1)


def single_mode(smiles: str, output_file: str, chem_name: str = None,
                casrn: str = None, dtxsid: str = None):
    """단일 화학물질 처리 모드"""
    print_banner()
    print(f"단일 화학물질 모드로 실행합니다.")
    print(f"SMILES: {smiles}")
    print(f"출력 파일: {output_file}\n")

    try:
        result = run_biotransformer_single(
            smiles=smiles,
            chem_name=chem_name,
            casrn=casrn,
            dtxsid=dtxsid,
            output_file=output_file
        )

        print(f"\n예측 완료!")
        print(f"결과가 '{output_file}'에 저장되었습니다.")

        if result.get('output'):
            total_metabolites = sum(len(out.get('successors', [])) for out in result['output'])
            print(f"예측된 대사체 수: {total_metabolites}")

    except Exception as e:
        print(f"오류 발생: {e}")
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(
        description='SimBT - BioTransformer 대사 예측 도구',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
사용 예시:
  # 대화형 모드
  SimBT.exe

  # 단일 화학물질 처리
  SimBT.exe -s "CC(C)CC1=CC=C(C=C1)C(C)C(O)=O" -o result.json

  # 배치 처리
  SimBT.exe -b input.json -o results.json

입력 JSON 형식 (배치 모드):
  [
    {"smiles": "CCO", "chem_name": "Ethanol", "casrn": "64-17-5"},
    {"smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(O)=O", "chem_name": "Ibuprofen"}
  ]
        """
    )

    parser.add_argument('-s', '--smiles', type=str, help='단일 SMILES 문자열')
    parser.add_argument('-n', '--name', type=str, help='화학물질 이름 (선택)')
    parser.add_argument('-c', '--casrn', type=str, help='CAS 등록 번호 (선택)')
    parser.add_argument('-d', '--dtxsid', type=str, help='EPA DTXSID (선택)')
    parser.add_argument('-b', '--batch', type=str, help='배치 처리용 입력 JSON 파일')
    parser.add_argument('-o', '--output', type=str, default='result.json', help='출력 JSON 파일 (기본: result.json)')

    args = parser.parse_args()

    if args.batch:
        # 배치 모드
        batch_mode(args.batch, args.output)
    elif args.smiles:
        # 단일 화학물질 모드
        single_mode(
            smiles=args.smiles,
            output_file=args.output,
            chem_name=args.name,
            casrn=args.casrn,
            dtxsid=args.dtxsid
        )
    else:
        # 대화형 모드
        interactive_mode()


if __name__ == '__main__':
    main()
