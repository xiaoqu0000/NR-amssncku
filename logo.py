
##################################################################
##
## 该文件设定程序的 logo | This file sets the logo of the program
## 小曲 | XiaoQu
## 2026/01/04 --- 2026/10/20
##
##################################################################

import os
import sys

##################################################################

## 终端是否支持 ANSI 颜色（重定向到文件、NO_COLOR、旧版 Windows 控制台时关闭）
## whether the terminal supports ANSI colours (off when redirected, for NO_COLOR,
## or on legacy Windows consoles)

def _supports_color():

    if ( os.environ.get("NO_COLOR") is not None ):
        return False
    if not sys.stdout.isatty():
        return False
    if ( os.name == "nt" and "WT_SESSION" not in os.environ and "ANSICON" not in os.environ ):
        return False
    return True

##################################################################

## AMSS-NCKU 的斜体字（5 行，等宽）| slanted 5-row block letters of AMSS-NCKU

ART = [
    r"    _    __  __ ____ ____      _   _  ____ _  __ _   _ ",
    r"   / \  |  \/  / ___/ ___|    | \ | |/ ___| |/ /| | | |",
    r"  / _ \ | |\/| \___ \___ \    |  \| | |   | ' / | | | |",
    r" / ___ \| |  | |___) |__) |   | |\  | |___| . \ | |_| |",
    r"/_/   \_\_|  |_|____/____/    |_| \_|\____|_|\_\ \___/ ",
]

## 横幅下方的一行说明 | the tagline under the banner

TAGLINE = [
    "Numerical Relativity  ·  Adaptive Mesh Refinement",
    "AMSS, Chinese Academy of Sciences  ·  National Cheng Kung University",
    "https://nr-amss-ncku.cn/",
]

##################################################################

## 输出本程序的 logo | Print the logo of this program

def print_logo():

    color = _supports_color()

    c_frame = "\033[36;1m" if color else ""      # 青色边框 | cyan frame
    c_art   = "\033[1m"    if color else ""      # 加粗标题 | bold banner
    c_text  = "\033[2m"    if color else ""      # 暗色说明 | dim text
    c_reset = "\033[0m"    if color else ""

    width = max( [ len(line) for line in ART ] + [ len(line) for line in TAGLINE ] ) + 6

    rule = "=" * width
    blank = " " * width

    print()
    print(c_frame + rule + c_reset)
    print(c_frame + blank + c_reset)

    for line in ART:
        print(c_frame + " " + c_reset + c_art + line.ljust(width - 2) + c_reset + c_frame + " " + c_reset)

    print(c_frame + blank + c_reset)

    for line in TAGLINE:
        print(c_frame + " " + c_reset + c_text + line.ljust(width - 2) + c_reset + c_frame + " " + c_reset)

    print(c_frame + blank + c_reset)
    print(c_frame + rule + c_reset)
    print()

    return

##################################################################

if __name__ == "__main__":
    print_logo()

##################################################################
