# 双墙前缀链和普通弦八库复核

2026 年 12 月 3 日。[完整推导](../../../../scalar/shear_wall_chord.md) · [证书与逐组计数](report.json) · [卡片](card.json)。沿用第 265 阶段的两个原始逐根表，并提取原 72 份压缩记录的四维箱坐标。没有新开链。

在独立包根目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_wall_chord`，需 Python 3、NumPy、SciPy 和 SymPy，保留断言。输出与 report.json 对照。整数多项式核验共 29 个末块。另有 5200 步的有理反向检验。旧 Student 统计按浮点计算，主证明和反向判定不依赖其舍入。未作 Lean 形式化。

包中 cells.gz 解压为 int8，轴顺序为根 24、近片 2、远片 2、库 8、记录 1024、四元数分量 4。每项为原十进制源乘四向下取整。旧四库各权 1，新四库各权 2。打包时在完整项目根目录另跑同一程序加 `--raw`，核对三个目录的串联 SHA256、行标、场长和全部分箱。原 72 份压缩记录没有重复收入小包，独立包从分箱和两张逐根表起算。若在有原档的独立副本重建 cells.gz，可在文件不存在时用 `--build`。

对照 [Foster 等的单侧界](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28) 和 [Jayram 的常数 4](https://www.stat.yale.edu/~yw562/teaching/SDS677/chainrule-H2.pdf)，只替换前缀链的代价。外部源沿用 48 小时快照 3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915。有限八库的逐对成本排除与双墙的衰减假设分别计费，均未定出指定相的质量间隙。
