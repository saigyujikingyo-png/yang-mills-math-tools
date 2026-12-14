# 复算记录

2026-12-13 于项目根目录执行。环境为 Python 3.12.3，SciPy 1.11.4，mpmath 1.2.1。默认标准库模式和数值模式均以退出码 0 完成。下列数值模式包含全部默认断言。[命令与材料索引](README.md) · [源文件](check.py)

~~~text
lift: UV 3/5, trace density 1/30, Mellin witness negative at 1/10 and positive at 5
signed-coordinate action: orders <4 multiplicity 0, order 4 multiplicity 1
angular flux: R/C=3, B/C=-1, canonical trace integral/C=2
mass: V(6)=4.482471765424, V'(6)=1.007404044053, g6(0)=0.732471765424
cumulative: negative credit=0.892364795436, endpoint cost 319/40 < 8
chords: 60 dyadic strict countertests, 12 independent exact Muntz systems
norm and comparison: mirror costs, Abel bound, resolvent mass 6/5, renewal inverse
charges: 1500 boosted contractions, two spacelike margins, inverse-moment iteration
Gram: 12 confluent checks, 5 exact distinct-node trials, limiting constant 720
Gram n=10 scaled optimum and trial: 195.149 1017.76
all words: two boosts, bilateral band envelopes, 125 transverse polarizations
flat pair: 6 dyadic products, power and logarithmic moments through degree 16
four-point rows: 6 exact rational Gram tests through N=27, 794 fast coefficients
rectangular spin: reflected sign, flux coefficient -15, 368 ellipse identities
square: rate constant 15, 4 exact Wick rectangles, 100 separate calibrations
quadrature: maximum shell error 8.45e-15
log t=  50  log t * (V - V(6))=1.151417773  target=1.108144448
log t= 500  log t * (V - V(6))=1.112345241  target=1.108144448
log t=5000  log t * (V - V(6))=1.108563310  target=1.108144448
spacelike derivative: maximum relative error 2.22e-16
boosted band derivative: maximum relative error 1.06e-10
rational four-point row: maximum scaled quadrature error 2.7e-16
rectangular Ward: free scalar flux / C(2) = -15.0000000000
flat finite-product |I_0| at t=1,0.1,0.01: 5.03274e-5 2.20994e-13 6.96017e-30
Gram n=12   D_n C(2l)/C(L_n)=236.44268545  target=720
Gram n=24   D_n C(2l)/C(L_n)=397.95358303  target=720
Gram n=48   D_n C(2l)/C(L_n)=529.75490313  target=720
Gram n=96   D_n C(2l)/C(L_n)=615.86857427  target=720
PASS
~~~

## 判读

* 角通量使用单位三球面积概率的 24 点求积。脚本先对全部坐标四次单项式核实求积，再作 Wick 收缩。自旋二收缩覆盖整数动量和两个正质量平方，另独立核实横向剪切。
* \(\pi\) 用 Machin 公式和交错级数有理夹逼，\(\log2\) 用双曲反正切级数的有理尾界。脚本严格验证 \(4.48247176542<V(6)<4.48247176543\) 和 \(1.00740404405<V'(6)<1.00740404406\)。显示的更多位是浮点输出。
* 有限乘积检验在 \(\delta=1\) 构造分段常数的实际有符号密度，在每段直接积分。对数矩的 \(\log2\) 系数和有理项分开验证。数值另算 [FLAT](FLAT.md) 的 \(I_0(t^2/4)\)。此处 \(t\) 为分离距离，16 阶指保留前 16 个二重零点。数值打印的 \(I_0\) 不含张量微分。
* 楔区导数的独立测试用一维快度壳，两端紧支撑空间样条的 Fourier 因子为 \(\operatorname{sinc}(ap)^{2M}\)。取 \(a=0.3,\ M=5,\ d=4.6>2Ma\)，分别在实动量振荡积分和复 boost 后的非负积分上求 \(-\partial_d\)，包含 \(2J\) 次空间导数，\(J=1,2\)。这只是测试恒等式的单壳模型。
* [ROWS (119)](ROWS.md) 对两种端点选择验证了准确的基函数、简单极点留数、正定 Gram 及半平面模界。在 [POINTS (127)](POINTS.md) 规定的节点上，将 [rows.py](rows.py) 的 \(1^2+8^2+27^2=794\) 个有理系数逐一与直接留数法比对，包括上、下三角及对角线。另取三个有理节点，将系数矩阵与 (121) 的实轴 Cauchy 权积分逐项比对。
* [RECTANGLE (128)–(136)](RECTANGLE.md) 分别按三维矩阵作用与双槽展开核对旋转导数、反射负号、三个生成元的平方和及多项式延拓的 368 个有理变换。数值部分独立以 \(J=-T\) 的无质量标准标量用 Wick 规则求球面三点及二点。轴距为 2，球半径为 1，角积分比值为 \(-15\)。
* [SQUARE (137)–(142)](SQUARE.md) 检验角带常数及其有理上界，另用同一自由标量的四点 Wick 收缩直接比较 \(G_R\)、两个 \(P_i\) 的正性、随宽递减及 (142)。省去各条传播子的 \(1/(2\pi^2)\) 公因子，精确有理计算 4 个宽度及 100 组相对校准，包括负值。该复算不假定 Wilson 四点高斯化。
* Gram 复算取 \(C(t)=t^{-6},\ t_i=1+i/n\)。有理数部分包含任意有限节点相合后的 Laguerre 矩阵校验和实际互异节点试验函数与最小值的比较。高精度部分使用 \(4n+50\) 位十进制运算并核实原矩阵残差小于 \(10^{-20}\)。96 阶的数值距离极限仍明显，不能用有限阶的接近程度代替 [GRAM (73)](GRAM.md) 的证明。
* 本次没有输入原 Wilson 样本或假设任何实测长距符号。数值误差只用于公式交叉检查，未作为数学界使用。

