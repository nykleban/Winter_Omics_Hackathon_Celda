import nbformat as nbf
nb = nbf.v4.new_notebook()
M = lambda s: nb.cells.append(nbf.v4.new_markdown_cell(s))
C = lambda s: nb.cells.append(nbf.v4.new_code_cell(s))
M("""# Опційно: GPU (CUDA)
Основна задача (52 лунки × 106 ознак) GPU **не потребує**. Ноутбук лише перевіряє відеокарту й готує PyTorch на випадок моделей на публічних наборах (LINCS, JUMP) у бонусі.

**Що було не так у попередній версії:** у команді встановлення лишився шаблон `cuXXX` замість реальної збірки, тому `pip` не знайшов `torch`, а далі `import torch` падав. Нижче тег підставлено (`cu128`), а перед завантаженням (~3 ГБ) перевіряється вільне місце на диску.""")
C("""import sys, shutil, subprocess, importlib.util
from pathlib import Path
print("Python:", sys.version.split()[0], "|", sys.executable)
if shutil.which("nvidia-smi"):
    print(subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"],
                         capture_output=True, text=True).stdout)
else:
    print("nvidia-smi не знайдено (немає драйвера NVIDIA або GPU)")""")
M("## 1. Місце на диску (помилка «Storage»/No space left найчастіше саме звідси)\nCUDA-збірка torch важить ~2.5-3 ГБ у завантаженні і більше після розпакування. Потрібно мінімум ~8 ГБ вільних на диску з Python і на диску з кешем pip (зазвичай C:).")
C("""import os, tempfile
for label, p in [("диск Python", sys.prefix), ("тимчасова папка", tempfile.gettempdir()), ("репозиторій", Path.cwd())]:
    free = shutil.disk_usage(p).free / 1e9
    print(f"{label:16s} {p}: вільно {free:6.1f} ГБ", "OK" if free > 8 else "<<< МАЛО")
print("кеш pip:", subprocess.run([sys.executable, "-m", "pip", "cache", "dir"], capture_output=True, text=True).stdout.strip())""")
M("""## 2. Версія torch: перевіряємо, качаємо лише за потреби
- torch з CUDA вже стоїть (версія з `+cu`) → нічого не качаємо;
- стоїть CPU-збірка → видаляємо її й ставимо CUDA-збірку `cu128`;
- torch немає → ставимо `cu128`.
Драйвер підтримує CUDA 13.x, тож `cu128` підходить. Після встановлення **перезапустіть ядро** і запустіть ноутбук з початку.""")
C("""from importlib import metadata
try:
    ver = metadata.version("torch")
except metadata.PackageNotFoundError:
    ver = None
print("встановлена версія torch:", ver)
if ver and "+cu" in ver:
    print("CUDA-збірка вже є: нічого не качаємо")
else:
    if ver:
        print("це CPU-збірка: замінюємо на CUDA")
        %pip uninstall -y torch torchvision torchaudio
    %pip install torch --index-url https://download.pytorch.org/whl/cu128 --no-cache-dir
    print("\\nГотово. Перезапустіть ядро і запустіть ноутбук з початку.")""")
M("## 3. Перевірка, що torch бачить GPU")
C("""import torch
print("torch:", torch.__version__, "| збірка CUDA:", torch.version.cuda)
print("cuda доступна:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("GPU:", torch.cuda.get_device_name(0), f"| пам'ять {torch.cuda.get_device_properties(0).total_memory/1e9:.1f} ГБ")
    x = torch.randn(2048, 2048, device="cuda"); y = x @ x; torch.cuda.synchronize()
    print("матричне множення на GPU OK:", y.device)
else:
    print("CUDA не видно. Найчастіше: встановлена CPU-збірка. Виконайте `%pip uninstall -y torch` і повторіть крок 2.")""")
M("## 4. Підключення до коду проєкту")
C("""ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src"))
from cellpaint.device import describe, get_device
print(describe()); DEVICE = get_device("cuda"); print("device:", DEVICE)""")
nbf.write(nb, "notebooks/03_gpu_check.ipynb")
