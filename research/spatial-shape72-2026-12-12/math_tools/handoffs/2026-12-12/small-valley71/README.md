# 常值模的一步离井、谱底与热迹

空间 \(V=L_1L_2L_3\)，\(\kappa=(\beta V)^{-1/3}\)。低模是三个李代数变量 \(x_i\) 的函数。李代数无中心，尤其允许任意紧连通非阿贝尔简单群。取
\[
 Q=\tfrac12\sum_{i<j}|[x_i,x_j]|^2,\qquad H=-\Delta/2+Q,\qquad
 A_\kappa=e^{-W_\kappa/2}e^{\kappa\Delta/2}e^{-W_\kappa/2}.
\]
在一步两个端点对窗口限域，函数零延拓。可限制到三根变量共同 Ad 不变的子空间。

* [OSCILLATOR (3)–(8)](OSCILLATOR.md) 给常值 Wilson 磁项的相对二次误差。在 \(W_\kappa\ge a\kappa Q,\ \kappa|x|\le r\) 下有
\(\langle I-A_\kappa\rangle\ge c_r\kappa\langle |x|\rangle\)，没有负常数。证明先在三指标球面上平均冻结方向，再对另两方向作一维谐振子分解。
* [LIMIT (9)–(16)](LIMIT.md) 给紧性和完整的下极限。即使扣 \(B\kappa^2|x|^2+o(\kappa)\)，只要 \(Br<c_r\)，内外切分后仍保留完整 \(H\)。两侧比较还给范数预解式收敛。第 5 节核对了 \(L_i\le\beta^{1/100}\) 时的窗口。
* [SPECTRUM (17)–(25)](SPECTRUM.md) 给 \(E_0>0\) 单重，\(E_1>E_0\)，固定簇逐项收敛，低能计数至多 \(C E^{9d/2}\)。原标量步的 \(\lfloor t/\kappa\rfloor\) 次幂在各 \(t\ge t_0>0\) 上以迹范数一致趋于 \(e^{-tH}\)，除以各自首值后也成立。
* [AGMON (26)–(32)](AGMON.md) 给低能离井指数矩、连续态 \(e^{c(|x|+|[x,x]|)}\) 加权平方可积，以及**精确标量 Wilson 步**的次项
\(-\kappa^{-1}\log\lambda_{\kappa,E,j}=E-\kappa^2\rho_{E,j}+O_E(\kappa^4)\)。
\(\rho_{E,j}\) 是 \(L_6+|\nabla Q|^2/24\) 在该连续能级上的压缩本征值。一般型误差只在所证精度内使用。

本包不从标量窗口直接推完整转移的物理质量隙。其他井、快模和中心扇区需在原格另行处理。若李代数含非零中心，中心方向的平移已破坏离井下端和预紧。

## 复算

仅用 Python 3 标准库，启用断言，在本目录运行

~~~sh
python3 -B check.py
~~~

程序用 \(SU(2)\) 四元数核对交换子归一、振子积分、谱计数常数和有号核的切分恒等式，以有理数非交换多项式独立核验四阶展开及压缩符号。有限核算不代替正文的紧性和谱极限证明。末行应为 `small-valley71 checks passed`。
