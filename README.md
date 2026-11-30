```
from pathlib import Path

BASE_PROJECT = Path("")

# Pasta de configuração do projeto
PROJECT_CONFIG = BASE_PROJECT / "project_config"

# Arquivos de entrada e saídas por etapa do pipeline
PROT_ARCHIVES = BASE_PROJECT / "prot_archives"
SIGNALP_ARCHIVES = BASE_PROJECT / "signalp_archives"
DEEPTMHMM_ARCHIVES = BASE_PROJECT / "deeptmhmm_archives"
SELECT_DOMAIN_DIR = BASE_PROJECT / "select_domain"
FOLDSEEK_ARCHIVES = BASE_PROJECT / "foldseek_archives"
RESULTS_DIR = BASE_PROJECT / "results"

# Saídas do SignalP 6
SIGNALP_OUTPUT = SIGNALP_ARCHIVES / "signalp6_output"

# Recursos locais e bancos do Foldseek
FOLDSEEK_PDB_DIR = FOLDSEEK_ARCHIVES / "pdb_db"
FOLDSEEK_PDB_DB = FOLDSEEK_PDB_DIR / "pdb"
FOLDSEEK_SWISSPROT_DIR = FOLDSEEK_ARCHIVES / "afdb_swissprot_db"
FOLDSEEK_SWISSPROT_DB = FOLDSEEK_SWISSPROT_DIR / "afdb_swissprot"
PROSTT5_WEIGHTS = FOLDSEEK_ARCHIVES / "prostt5_weights" / "prostt5-f16.gguf"
FOLDSEEK_TMP_DIR = FOLDSEEK_ARCHIVES / "tmp"

# Cache de anotação e lista padrão de proteínas (UniProt IDs)
ANNOTATION_CACHE_FILE = RESULTS_DIR / "annotation_cache.json"
PROTEINS_LIST_FILE = PROJECT_CONFIG / "proteins_list.txt"
```
