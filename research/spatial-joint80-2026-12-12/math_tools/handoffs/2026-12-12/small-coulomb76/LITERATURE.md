# 对照小盒文献中的两个积分

以下只对照立方 \(SU(2)\)。约定来自 [十月项目的矩阵群](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 和 [Wilson 价格](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。取基本表示，归一实迹内积下 \(i\sigma_a\) 是单位向量，\(\sigma_a\) 是 Pauli 矩阵。沿一条常边轨道，写整圈为 \(\exp(i\sigma_3\theta/2)\)。一次中心步从 \(\theta=0\) 到 \(2\pi\)。伴随色的三个角为 \(0,\theta,-\theta\)，故无量纲势是
\[
                   \widetilde V_1(\theta)=2F(\theta).
\]
这里包括零空间动量带来的尖点。[van Baal 1986 第 550 页式 (3)–(5)](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf#page=3) 的三维和正是 (P1) 立方情形的两倍。单轴等式与 [van Baal、Koller 1987 第 356 页式 (A.18)–(A.20)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=58) 相同，对照 [NUMBERS (N2)](NUMBERS.md) 有 \(a_n=\pi f_n/2\)。

## 1　指数归一与积分的符号

[原刊第 331 页式 (7.9)–(7.12)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=33) 的两个积分按本稿符号满足
\[
 S_{\rm lit}=\int_0^{2\pi}\sqrt{2\widetilde V_1(\theta)}\,d\theta=2S,
 \qquad
 T_{\rm lit}=\int_0^{2\pi}\frac{d\theta}{\sqrt{2\widetilde V_1(\theta)}}=T.
                                                                  \tag{L1}
\]
Wilson 裸格参数 \(\beta=4/g_0^2\)，故 \(h=\beta^{-1/2}=g_0/2\)，
\(S/h=2S/g_0\)。\(\beta=4/g_0^2\) 也可由对数变量
\(X=i\sigma_a X^a/2\) 的价格二次项 \(\beta\sum_a(X^a)^2/8\) 与标准 \(1/(2g_0^2)\) 配准。这里核对耦合约定和几何系数，未将重整耦合 \(g(L)\) 逐点等同于 \(g_0\)。

沿 [AXIS (6)](../spatial-flux76/AXIS.md) 的直线路径，弧元为
\(dl=\sqrt V\,d\theta/(2m)\) 且 \(\mathcal D=2\Phi_i(\theta)\)。若把作用内的势减去正数 \(e\)，则在小 \(e\) 下
\[
 \begin{split}
 \int\sqrt{2(\mathcal D-e)_+}\,dl
   &= S_i^{\rm lat}-e\,T_*+O_d((me)^{3/2}),\\
 T_*=\int\frac{dl}{\sqrt{2\mathcal D}}
   &=\frac{\sqrt V}{2\sqrt m}T_m,\qquad
 T_m=\int_0^{2\pi}\frac{d\theta}{\sqrt{4F_m(\theta)}} .
 \end{split}                                                       \tag{L2}
\]
确实 (P2) 在有界椭率下给 \(m\mathcal D\asymp\delta\)，在 \(\delta\lesssim me\) 积分被减项、原项与线性项，合计 \(O_d((me)^{3/2})\)。在其余部分取足够大的切分常数，直接积分二阶余项 \(O_d((me)^2\delta^{-3/2})\)。同一比较还给 \(T_m=T+O(m^{-2})\) 对立方。这里尚未声称整个原格谱的次指数由这条直线积分控制。

若 \(E_0\) 是本度量的慢算子真空，\(\epsilon\) 是单位叉积约定的真空，伸缩给 \(E_0=2^{2/3}\epsilon\)。立方时 \(\kappa=h^{2/3}/m\)，\(T_*=mT_m/2\)。因此取 \(e=\kappa E_0\)，指数的前两项为
\[
        -\frac{S_i^{\rm lat}}{h}+\frac{\kappa E_0 T_*}{h}
          =-\frac{2S_i^{\rm lat}}{g_0}
                        +\frac{\epsilon T_m}{g_0^{1/3}}.           \tag{L3}
\]
次项正号和 \(1/3\) 次幂与 [1986 年第 553 页式 (17)](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf#page=6)、[同年第 395 页式 (26)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/NPB273_387.pdf#page=9) 及 [1987 年式 (7.10)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=33) 一致。

## 2　数值逐项核对

区间见 [NUMBERS](NUMBERS.md) 和 [check.py](check.py)。下表复算列只列若干前位，判定用程序外包。

| 量 | 原刊数值 | 复算 |
|---|---:|---:|
| \(10^2 a_1\) | 2.7052746 | 2.705274687233966 |
| \(10^5 a_2\) | 1.6048745 | 1.604874471177315 |
| \(10^8 a_3\) | 1.6065690 | 1.606569180400988 |
| \(10^{11} a_4\) | 1.9385627 | 1.938562934066134 |
| \(S_{\rm lit}\) | 12.4637 | 12.46372455483056 |
| \(T_{\rm lit}\) | 3.9186 | 3.91831286309411 |
| \(\widetilde V_1(\pi)\) | 3.210 | 3.21048194872395 |

前四行对照 [原刊式 (A.20)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=58)。前两项分别符合截断和四舍五入，第三、四项的末位存在约两单位偏差。第五、六行对照 [原刊第 332 页式 (7.17)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=34)，第七行对照 [综述第 13 页图 4](https://arxiv.org/pdf/hep-ph/0008206#page=13)。主指数与峰值均符合给定精度。下面证明 \(T\) 的差异超出所列 \(a_n\) 的尾数差异。

### 对 \(T\) 的二阶展开重新分部

记 \(z=\cos w,\ c_n=(-1)^n\)，角均值为 \(\langle\cdot\rangle\)。由 (N2)–(N3)，
\[
 T_0=\frac\pi2\sqrt{2\pi},\qquad T/T_0=\langle(1+\eta)^{-1/2}\rangle,\quad
 \eta=\frac4{\pi^2}\sum_{n\ge1}a_n
                 \frac{1-c_n\cos(n\pi z)}{\sin^2 w}.
\]
取 \(J_0(b)=\langle\cos(bz)\rangle,\ J_1(b)=-J_0'(b)\)。若 \(f(z)\) 端点为零，则以 \(-\cot w\) 为原函数分部有
\(\langle f(z)/\sin^2w\rangle=-\langle z f'(z)\rangle\)，此处 \(f\) 光滑。一次项取 \(f=1-c_n\cos(n\pi z)\)，结果为 \(-n\pi c_n J_1(n\pi)\)。

二次项取 \(f=(1+\cos\pi z)^2\) 并设 \(A=-z f'(z)=\pi z(2\sin(\pi z)+\sin(2\pi z))\)。
\(-\cot w-\cot^3w/3\) 的导数为 \(\sin^{-4}w\)，端点乘积为零。故
\[
 \left\langle\frac{f}{\sin^4 w}\right\rangle
   =\tfrac23\langle A\rangle+\tfrac13\langle A/\sin^2w\rangle
   =\tfrac23\langle A\rangle-\tfrac13\langle zA'(z)\rangle .
\]
再用
\(\langle z^2\cos(bz)\rangle=J_0(b)-J_1(b)/b\)，这从
\(\langle\frac d{dw}(\sin w\sin(b\cos w))\rangle=0\) 得到。最后
\[
 \left\langle\frac{f}{\sin^4w}\right\rangle
       =\frac\pi3\left[
           4J_1(\pi)+2J_1(2\pi)-2\pi J_0(\pi)-2\pi J_0(2\pi)
                      \right].
\]
所以按 \(a_n\) 权重 \(n\) 留到二阶，应有
\[
 \frac{T}{T_0}=1-\frac{2a_1}{\pi}J_1(\pi)
        +\frac{4a_2}{\pi}J_1(2\pi)
        +\frac{2a_1^2}{\pi^3}\left[
          4J_1(\pi)+2J_1(2\pi)-2\pi J_0(\pi)-2\pi J_0(2\pi)
                               \right]+\cdots .                    \tag{L4}
\]
可将 \(a_n\) 先换成 \(u^n a_n\)，再于 \(u=0\) 对收敛级数取系数。[原刊第 332 页式 (7.16)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=34) 在 \(a_2\) 处多除一个 \(\pi\)，在两个 \(J_0\) 处分别印为 \(-3\pi,-\pi\)。按原式显示的项求得 \(3.918633944789\ldots\)，改用 (L4) 显示的项给 \(3.918316012527\ldots\)。程序对 \(J_\nu(b)\) 取
\(\sum_{j\ge0}(-1)^j(b/2)^{2j+\nu}/(j!(j+\nu)!)\) 的前六十项并用首个舍项夹逼。该式可直接从 \(J_0\) 的角积分作 Taylor 展开和求导得到。

还有一个独立于高阶截断的单边核对。只留 \(a_1\) 使 \(T\) 增加，再用
\((1+x)^{-1/2}\le1-x/2+3x^2/8\) 对 \(x\ge0\)。故删除 (L4) 的 \(a_2\) 项与省略号后得到严格上界，数值小于 \(3.918333100077\)。即使不计算剩下的非零模式也已排除 \(3.9186\)。结论只涉及 (L1) 的积分，不依赖对任何谱余项的假说。

### 综述排印与复核来源

[2000 年综述第 9 页式 (8)](https://arxiv.org/pdf/hep-ph/0008206#page=9) 的三维和分母印作 \(\pi^3\)，按 (P1) 和 1986 年原刊式 (3) 应为 \(\pi^2\)。否则该综述同页的尖点斜率及图 4 的峰值都会小一因子 \(\pi\)。[第 11 页式 (12)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 的次项分母为 \(g^{2/3}\)，和三篇原刊及 (L3) 不一致。这里没有依赖综述的这两处公式。

本地核过公开原文，未将扫描件收入项目。

| 公开 PDF | SHA-256 |
|---|---|
| [Nucl. Phys. B 264 (1986) 548](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf) | a7e8e1bfd9635a47949bcabe7ae6630615175434b043ebdf5e83031c88d19e7d |
| [Nucl. Phys. B 273 (1986) 387](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/NPB273_387.pdf) | f66b0374b26ebdb80fbca54a26b7bf7b3184a9c4ee921d8bf8e36fb08c073133 |
| [Ann. Phys. 174 (1987) 299](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf) | 270b8bf07a3e7347372fbaee10c2d2e8d2e9a39ec768ec0dfcb5ccc20f2fd39e |
| [hep-ph/0008206](https://arxiv.org/pdf/hep-ph/0008206) | 9aa96074c06a32159e6770d513590d9c93938ea96b18dc3ee70c2f2c6a034ace |
