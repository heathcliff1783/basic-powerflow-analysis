"""
csv_save.py

提供简单的 API 来捕获程序中所有通过 print 输出的文本，并把每一条输出写入到项目根目录下 `output/result.csv`。

用法示例：
    from csv_save import start_capture, stop_capture
    start_capture()            # 开始捕获所有 print
    print("hello world")      # 既会打印到终端，也会写入 output/result.csv（默认行为）
    stop_capture()             # 恢复原始 print，并关闭文件句柄

CSV 格式（每行）：message（不包含时间戳）

实现细节：
- 自动创建 `output` 目录（如果不存在）。
- 如果目标 CSV 文件不存在，会写入表头（message）。
- 支持可选参数 echo（是否仍把消息输出到原始 stdout，默认为 True）。
- 线程安全性：简单锁保护写入。
"""

import builtins
import csv
import os
import threading
import datetime
from typing import Optional

_repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
_output_dir = os.path.join(_repo_root, 'output')
_default_csv = os.path.join(_output_dir, 'result.csv')

_lock = threading.RLock()
_original_print = None
_file_handle = None
_csv_writer = None
_current_echo = True


def _ensure_output_dir():
    os.makedirs(_output_dir, exist_ok=True)


def start_capture(filename: Optional[str] = None, echo: bool = True):
    """开始捕获 print 输出并写入 CSV。

    默认行为：为每次运行创建一个新的子目录 `output/<timestamp>/` 并在其中写入文件
    `<timestamp>_result.csv`。

    参数:
      filename: 可选，指定输出 CSV 路径（相对或绝对）；如果提供则使用该路径（不会自动在
                timestamp 子目录下创建新的文件名），但仍会创建父目录。
      echo: 是否仍将消息输出到原始 stdout（默认 True）。
    """
    global _original_print, _file_handle, _csv_writer, _current_echo

    # 如果没有指定 filename，则为本次运行创建一个新的 timestamp 子目录和带 timestamp 的文件名
    if filename is None:
        ts = datetime.datetime.now().strftime('%Y%m%dT%H%M%S')
        run_dir = os.path.join(_output_dir, ts)
        os.makedirs(run_dir, exist_ok=True)
        filename = os.path.join(run_dir, f"{ts}_result.csv")
    else:
        # 确保父目录存在
        dirpath = os.path.dirname(os.path.abspath(filename))
        if dirpath and not os.path.exists(dirpath):
            os.makedirs(dirpath, exist_ok=True)

    # 如果已经捕获中，先不重复替换
    if _original_print is not None:
        # 已在捕获中，更新 echo 与文件（如果不同）
        _current_echo = echo
        return

    # 保存原始 print
    _original_print = builtins.print
    _current_echo = echo

    # 打开文件，并写入 header（若是新文件） — 只包含 message
    is_new = not os.path.exists(filename)
    _file_handle = open(filename, mode='a', encoding='utf-8', newline='')
    _csv_writer = csv.writer(_file_handle)
    if is_new:
        _csv_writer.writerow(['message'])
        _file_handle.flush()

    # 替换 builtins.print
    def _capture_print(*args, sep=' ', end='\n', file=None, flush=False, **kwargs):
        # 兼容 print 的签名；忽略 file 参数 — 我们总是把记录写到 CSV
        try:
            msg = sep.join(str(a) for a in args) + ('' if end == '' else end)
        except Exception:
            # 强健处理：如果某个对象不能直接 str()，使用 repr()
            msg = sep.join(repr(a) for a in args) + ('' if end == '' else end)

        with _lock:
            try:
                # 写入 CSV（去掉结尾换行），不包含时间戳
                _csv_writer.writerow([msg.rstrip('\n')])
                _file_handle.flush()
            except Exception:
                # 避免写入失败导致程序崩溃；仍然保留原始 print 行为
                pass

        if _current_echo:
            # 调用原始 print，把输出发送到原始 stdout
            try:
                _original_print(*args, sep=sep, end=end, file=file, flush=flush, **kwargs)
            except Exception:
                # 保守 fallback
                pass

    builtins.print = _capture_print


def stop_capture():
    """停止捕获，恢复原始 print，并关闭文件句柄。"""
    global _original_print, _file_handle, _csv_writer, _current_echo
    if _original_print is None:
        return

    # 恢复 print
    builtins.print = _original_print
    _original_print = None
    _current_echo = True

    # 关闭文件
    try:
        if _file_handle is not None:
            _file_handle.flush()
            _file_handle.close()
    finally:
        _file_handle = None
        _csv_writer = None


def is_capturing() -> bool:
    """返回当前是否正在捕获。"""
    return _original_print is not None


__all__ = [
    'start_capture',
    'stop_capture',
    'is_capturing',
]
