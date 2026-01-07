from pathlib import Path

# Apply a unified Matplotlib style (Arial) on import
try:
    import matplotlib as _mpl
    _mpl.rcParams.update({
        'font.family': 'Arial',
        'font.sans-serif': ['Arial'],
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'figure.dpi': 300,
        'savefig.dpi': 600,
        'axes.titlesize': 10,
        'axes.labelsize': 9,
        'font.size': 9,
        'legend.fontsize': 8,
    })
except Exception:
    # If Matplotlib is not available at import time, skip silently
    pass


def _parse_simple_yaml(path: Path) -> dict:
    cfg = {}
    current_map = cfg
    stack = []
    with open(path, 'r', encoding='utf-8') as f:
        for raw in f:
            line = raw.rstrip('\n')
            if not line.strip() or line.strip().startswith('#'):
                continue
            indent = len(line) - len(line.lstrip(' '))
            keyval = line.strip().split(':', 1)
            if len(keyval) != 2:
                continue
            key = keyval[0].strip()
            val = keyval[1].strip()
            # Normalize indentation level (2 spaces granularity)
            level = indent // 2
            # Adjust stack to level
            while stack and stack[-1][0] >= level:
                stack.pop()
            if val == '' or val == '|':
                # start of a nested map
                new_map = {}
                if stack:
                    stack[-1][1][key] = new_map
                else:
                    cfg[key] = new_map
                stack.append((level, new_map))
                current_map = new_map
            else:
                # scalar value; strip quotes
                if (val.startswith('"') and val.endswith('"')) or (val.startswith("'") and val.endswith("'")):
                    val = val[1:-1]
                # try to cast numbers
                if val.isdigit():
                    val_cast = int(val)
                else:
                    try:
                        val_cast = float(val)
                    except ValueError:
                        val_cast = val
                if stack:
                    stack[-1][1][key] = val_cast
                else:
                    cfg[key] = val_cast
    return cfg


def load_config() -> dict:
    cfg_path = Path(__file__).with_name('config.yaml')
    return _parse_simple_yaml(cfg_path)
