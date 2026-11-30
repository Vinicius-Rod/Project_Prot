import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import sys

sys.dont_write_bytecode = True

if "__file__" in globals():
    SCRIPT_DIR = Path(__file__).resolve().parent
else:
    SCRIPT_DIR = Path(
        os.environ.get(
            "SELECT_DOMAIN_SCRIPT_DIR",
            "/home/vinicius/Documentos/Project/project_config",
        )
    ).resolve()

PROJECT_ROOT = Path(
    os.environ.get("SELECT_DOMAIN_PROJECT_ROOT", str(SCRIPT_DIR.parent))
).resolve()


def _carregar_path_config():
    for p in (str(SCRIPT_DIR), str(PROJECT_ROOT)):
        if p not in sys.path:
            sys.path.insert(0, p)
    try:
        import path_config as modulo_cfg

        return modulo_cfg
    except ModuleNotFoundError:
        cfg_file = SCRIPT_DIR / "path_config.py"
        spec = importlib.util.spec_from_file_location("path_config", cfg_file)
        if spec is None or spec.loader is None:
            raise ModuleNotFoundError(f"Não foi possível carregar {cfg_file}")
        modulo_cfg = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(modulo_cfg)
        return modulo_cfg


cfg = _carregar_path_config()

try:
    from pymol import cmd
except ImportError as exc:
    raise RuntimeError(
        "Módulo 'pymol' não encontrado. Execute este script via `select_domain.sh` ou `pymol -cq`."
    ) from exc


def limpar_pycache(pasta: Path) -> None:
    pycache_dir = pasta / "__pycache__"
    if pycache_dir.exists() and pycache_dir.is_dir():
        shutil.rmtree(pycache_dir, ignore_errors=True)


def resolver_caminho(valor: object, padrao: Path) -> Path:
    if valor is None:
        return padrao.resolve()
    texto = str(valor).strip().strip('"').strip("'")
    if not texto:
        return padrao.resolve()
    caminho = Path(texto).expanduser()
    if not caminho.is_absolute():
        caminho = PROJECT_ROOT / caminho
    return caminho.resolve()


def obter_paths() -> dict[str, Path]:
    return {
        "prot_archives": resolver_caminho(
            getattr(cfg, "PROT_ARCHIVES", None),
            PROJECT_ROOT / "prot_archives",
        ),
        "select_domain_dir": resolver_caminho(
            getattr(cfg, "SELECT_DOMAIN_DIR", None),
            PROJECT_ROOT / "select_domain",
        ),
        "signalp_output": resolver_caminho(
            getattr(cfg, "SIGNALP_OUTPUT", None),
            PROJECT_ROOT / "signalp_archives" / "signalp6_output",
        ),
        "deeptmhmm_archives": resolver_caminho(
            getattr(cfg, "DEEPTMHMM_ARCHIVES", None),
            PROJECT_ROOT / "deeptmhmm_archives",
        ),
        "lista_padrao": resolver_caminho(
            getattr(cfg, "PROTEINS_LIST_FILE", None),
            SCRIPT_DIR / "proteins_list.txt",
        ),
    }


def parsear_tokens(texto_bruto: str) -> list[str]:
    tokens: list[str] = []
    vistos: set[str] = set()
    for linha in texto_bruto.splitlines():
        sem_comentario = linha.split("#", 1)[0].strip()
        if not sem_comentario:
            continue
        for tok in re.split(r"[\s,;]+", sem_comentario):
            limpo = tok.strip()
            chave = limpo.upper()
            if chave and chave not in vistos:
                vistos.add(chave)
                tokens.append(limpo)
    return tokens


def extrair_filtro_de_args(args_lista: list[str]) -> tuple[bool, list[str]]:
    arquivo_lista = ""
    posicionais: list[str] = []
    i = 0
    while i < len(args_lista):
        item = args_lista[i].strip()
        if item == "--arquivo" and i + 1 < len(args_lista):
            arquivo_lista = args_lista[i + 1].strip()
            i += 2
            continue
        if item.startswith("--arquivo="):
            arquivo_lista = item.split("=", 1)[1].strip()
            i += 1
            continue
        if item:
            posicionais.append(item)
        i += 1

    if arquivo_lista:
        caminho_arq = resolver_caminho(arquivo_lista, PROJECT_ROOT / arquivo_lista)
        if caminho_arq.is_file():
            return True, parsear_tokens(caminho_arq.read_text(encoding="utf-8"))
        return True, []

    if posicionais:
        return True, parsear_tokens(" ".join(posicionais))

    return False, []


def corresponde_alvo(nome_pasta: str, filtros: list[str]) -> bool:
    pasta_up = nome_pasta.upper()
    for f in filtros:
        f_up = f.upper()
        if pasta_up == f_up or pasta_up.startswith(f"{f_up}_") or pasta_up.endswith(f"_{f_up}"):
            return True
    return False


def descobrir_amostras(paths: dict[str, Path]) -> list[str]:
    nomes: list[str] = []
    vistos: set[str] = set()

    for base in (paths["prot_archives"], paths["deeptmhmm_archives"], paths["signalp_output"]):
        if not base.exists():
            continue
        for sub in sorted(base.iterdir()):
            if sub.is_dir() and sub.name not in vistos:
                vistos.add(sub.name)
                nomes.append(sub.name)
    return nomes


def resolver_amostras(paths: dict[str, Path]) -> list[str]:
    todas = descobrir_amostras(paths)

    filtro_env = os.environ.get("SELECT_DOMAIN_AMOSTRAS", "").strip()
    if filtro_env:
        filtros = parsear_tokens(filtro_env)
        return [a for a in todas if corresponde_alvo(a, filtros)]

    args_env = os.environ.get("SELECT_DOMAIN_ARGS", "").strip()
    args_tokens = args_env.split() if args_env else sys.argv[1:]
    filtro_ativo, filtros_cli = extrair_filtro_de_args(args_tokens)
    if filtro_ativo:
        return [a for a in todas if corresponde_alvo(a, filtros_cli)]

    lista_padrao = paths["lista_padrao"]
    if lista_padrao.is_file():
        filtros_arq = parsear_tokens(lista_padrao.read_text(encoding="utf-8"))
        if filtros_arq:
            return [a for a in todas if corresponde_alvo(a, filtros_arq)]

    return todas


def encontrar_arquivo(pasta: Path, padroes: list[str]) -> Path | None:
    if not pasta.exists():
        return None
    for padrao in padroes:
        matches = sorted(pasta.glob(padrao))
        if matches:
            return matches[0]
    return None


def parse_signalp(arquivo_txt: Path | None) -> dict:
    info = {
        "arquivo": str(arquivo_txt) if arquivo_txt else None,
        "prediction": None,
        "cs_left": None,
        "cs_right": None,
        "mature_start": None,
    }
    if not arquivo_txt or not arquivo_txt.exists():
        return info

    for linha in arquivo_txt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not linha.strip() or linha.startswith("#"):
            continue
        cols = linha.split("\t")
        if len(cols) >= 2:
            info["prediction"] = cols[1].strip()
        m = re.search(r"CS pos:\s*(\d+)\s*-\s*(\d+)", linha)
        if m:
            cs_left = int(m.group(1))
            cs_right = int(m.group(2))
            info["cs_left"] = cs_left
            info["cs_right"] = cs_right
            info["mature_start"] = cs_right
        break
    return info


def parse_deeptmhmm_gff3(arquivo_gff: Path | None) -> dict:
    info = {
        "arquivo": str(arquivo_gff) if arquivo_gff else None,
        "length": None,
        "signal": None,
        "extracellular": [],
        "tmhelix": [],
        "cytoplasmic": [],
    }
    if not arquivo_gff or not arquivo_gff.exists():
        return info

    for linha in arquivo_gff.read_text(encoding="utf-8", errors="ignore").splitlines():
        linha = linha.strip()
        if not linha or linha.startswith("//"):
            continue
        m_len = re.match(r"^##\s+.*\bLength:\s*(\d+)", linha)
        if m_len:
            info["length"] = int(m_len.group(1))
            continue
        if linha.startswith("#"):
            continue

        cols = linha.split("\t")
        if len(cols) < 5:
            continue
        feature = cols[2].strip().lower()
        start = int(cols[3].strip())
        end = int(cols[4].strip())

        if feature == "signal":
            info["signal"] = (start, end)
        elif feature == "extracellular":
            info["extracellular"].append((start, end))
        elif feature in ("tmhelix", "beta"):
            info["tmhelix"].append((start, end))
        elif feature == "cytoplasmic":
            info["cytoplasmic"].append((start, end))

    return info


def resolver_intervalo_extracelular(
    sp_info: dict,
    dtm_info: dict,
    tolerancia_sp_dtm: int = 2,
) -> tuple[int | None, int | None, list[str]]:
    avisos: list[str] = []
    extracellular_list = dtm_info.get("extracellular") or []

    if not extracellular_list:
        avisos.append("Nenhuma região 'Extracellular' encontrada no TMRs.gff3.")
        return None, None, avisos

    ec_start, ec_end = max(extracellular_list, key=lambda r: r[1] - r[0])
    inicio = ec_start
    fim = ec_end

    pred = (sp_info.get("prediction") or "").upper()
    sp_mature_start = sp_info.get("mature_start")
    dtm_signal = dtm_info.get("signal")

    if pred == "SP" and sp_mature_start is not None:
        if dtm_signal is not None:
            dtm_mature_start = dtm_signal[1] + 1
            if abs(sp_mature_start - dtm_mature_start) > tolerancia_sp_dtm:
                avisos.append(
                    f"Divergência entre SignalP (madura em {sp_mature_start}) e "
                    f"DeepTMHMM signal ({dtm_signal[0]}-{dtm_signal[1]}, madura em {dtm_mature_start})."
                )
        inicio = max(ec_start, sp_mature_start)
        if sp_mature_start > ec_start:
            avisos.append(
                f"Início ajustado para {inicio} (clivagem SignalP {sp_mature_start} > Extracellular {ec_start})."
            )
    elif pred and pred != "OTHER":
        avisos.append(
            f"Predição SignalP '{pred}' não tratada como Sec/SPI padrão; usando início Extracellular {ec_start}."
        )

    if inicio > fim:
        avisos.append(f"Intervalo inválido resultante ({inicio}-{fim}) após validação.")
        return None, None, avisos

    return inicio, fim, avisos


def recortar_pdb_pymol(
    pdb_in: Path,
    pdb_out: Path,
    start: int,
    end: int,
) -> int:
    obj_recorte = f"recorte_{start}_{end}"
    pdb_out.parent.mkdir(parents=True, exist_ok=True)

    cmd.reinitialize()
    cmd.load(str(pdb_in), "modelo_af")
    cmd.create(obj_recorte, f"modelo_af and resi {start}-{end}")
    cmd.delete("modelo_af")
    cmd.remove(f"{obj_recorte} and not resi {start}-{end}")
    cmd.show("cartoon", obj_recorte)
    cmd.spectrum("count", "rainbow", selection=f"{obj_recorte} and name CA")
    cmd.zoom(obj_recorte)
    cmd.save(str(pdb_out), obj_recorte)

    if not pdb_out.exists():
        raise RuntimeError(f"PyMOL não gerou o arquivo de saída esperado: {pdb_out}")

    ca_atoms = cmd.get_model(f"{obj_recorte} and name CA")
    return len({(a.chain, a.resi) for a in ca_atoms.atom})


def processar_amostra(amostra: str, paths: dict[str, Path], tolerancia: int) -> None:
    pasta_prot = paths["prot_archives"] / amostra
    pasta_sp = paths["signalp_output"] / amostra
    pasta_dtm = paths["deeptmhmm_archives"] / amostra
    pasta_out = paths["select_domain_dir"] / amostra

    pdb_in = encontrar_arquivo(pasta_prot, [f"{amostra}.pdb", "*.pdb"])
    sp_txt = encontrar_arquivo(pasta_sp, ["*prediction_results.txt", "*.txt"])
    dtm_gff = encontrar_arquivo(pasta_dtm, ["*TMRs.gff3", "*.gff3"])

    print(f"\n=== {amostra} ===", flush=True)
    print(f"  PDB entrada: {pdb_in}", flush=True)
    print(f"  SignalP txt: {sp_txt}", flush=True)
    print(f"  DeepTMHMM:   {dtm_gff}", flush=True)

    sp_info = parse_signalp(sp_txt)
    dtm_info = parse_deeptmhmm_gff3(dtm_gff)
    inicio, fim, avisos = resolver_intervalo_extracelular(sp_info, dtm_info, tolerancia)

    print(
        f"  SignalP:     {sp_info['prediction']} | CS: {sp_info['cs_left']}-{sp_info['cs_right']} (madura: {sp_info['mature_start']})",
        flush=True,
    )
    print(
        f"  DeepTMHMM:   signal={dtm_info['signal']} | extracellular={dtm_info['extracellular']}",
        flush=True,
    )

    for av in avisos:
        print(f"  [AVISO] {av}", flush=True)

    if inicio is None or fim is None:
        print(f"  [PULADO] Não foi possível determinar o intervalo extracelular para {amostra}.", flush=True)
        return

    if not pdb_in or not pdb_in.exists():
        print(f"  [PULADO] PDB não encontrado para {amostra} em {pasta_prot}.", flush=True)
        return

    pasta_out.mkdir(parents=True, exist_ok=True)
    pdb_out = pasta_out / f"{amostra}_extracellular_{inicio}-{fim}.pdb"
    n_res = recortar_pdb_pymol(pdb_in, pdb_out, inicio, fim)

    print(f"  Intervalo extracelular recortado: {inicio}-{fim}", flush=True)
    print(f"  PDB salvo: {pdb_out} ({n_res} resíduos CA no intervalo)", flush=True)

    relatorio = {
        "amostra": amostra,
        "pdb_entrada": str(pdb_in),
        "intervalo_extracelular": {"inicio": inicio, "fim": fim},
        "signalp": sp_info,
        "deeptmhmm": dtm_info,
        "avisos": avisos,
        "pdb_saida": str(pdb_out),
        "residuos_pdb": n_res,
    }
    (pasta_out / f"{amostra}_extracellular_info.json").write_text(
        json.dumps(relatorio, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )


def main() -> None:
    try:
        paths = obter_paths()
        paths["select_domain_dir"].mkdir(parents=True, exist_ok=True)

        amostras = resolver_amostras(paths)
        tolerancia = int(os.environ.get("SELECT_DOMAIN_TOLERANCIA", "2"))

        print(f"[INFO] Amostras detectadas: {amostras}", flush=True)

        if not amostras:
            print(
                "Nenhuma pasta de proteína encontrada em prot_archives, deeptmhmm_archives ou signalp_archives.",
                flush=True,
            )
            return

        for amostra in amostras:
            processar_amostra(amostra, paths, tolerancia)
    finally:
        limpar_pycache(SCRIPT_DIR)


if __name__ == "__main__":
    main()

if "__file__" not in globals():
    main()
