# 四环面长宽比较的原文核对与三种较低的起点

2026-12-03。固定各向同性、普通周期、同一裸参数的纯 \(SU(2)\) Wilson 格。用 \(Z(t)=Z(t,12,12,12)\)，所有迹保留全部物理态。下表每行是独立充分条件，格点率下端只列从 \(N\) 开始的统一值。记
\[
 p=Z(12)/Z(6)^2,\qquad q=Z(24)/Z(12)^2,\qquad
 W=Z(6,13,12,12)/Z(6,12,12,12)^{13/12}.
\]

| 输入 | \(N\) | 对每个 \(L\ge N\) 的 \(a\Delta_L\) 下端 |
|---|---:|---:|
| 只给 \(p\ge0.937995\) | 512 | 0.0000141824 |
| 只给[前缀损失](../adaptive-seed/GROWTH.md) \(C\le0.032028\) | 512 | 0.0000344513 |
| \(p\ge0.90,\ W\le0.97725\) | 512 | 0.0000141824 |
| \(p\ge0.20,\ q\ge0.9999\) | 256 | 0.0128669253 |

前两行只改有限段的整数取整。第三行保留第一根轴上已有的普通分母。第四行先在原空间内从六步换到十步，再增长空间，因此绕过了[旧首轴公式](../../../../scalar/mixed_paired_shape_bootstrap.md)中先用六步分母伸长空间的四分之一限制。后两行各多用一个压力量。表中没有一行已经由生产点数据证成。

## 原文到底给了哪一步

OpenAI 的 [O(4) 论文 §2，命题 2.2](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf#page=11)与[同一版本的证明源码第 35–155 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L35-L155)一致。其 \(p\) 是负对数纯度。记 \(F=\log Z\)，\(D_i\) 把第 \(i\) 边翻倍，\(h_i=2F-F\circ D_i\)。该文用
\[
 h_i(D_j\ell)=2h_i(\ell)-2h_j(\ell)+h_j(D_i\ell),
 \qquad h_i(D_i\ell)\le4h_i(\ell)^2\quad(h_i\le1/4).
\]
二维输入是 \(4F(n,n)-F(2n,2n)\le2^{-10}\)，\(n\ge4\) 偶。下一层的总差至多为原差平方的 44 倍。结论覆盖倍增宽度的转移隙与这些正方形周期盒的每个局域子列极限，率为 \((\log2)/n\)。[源码第 158–205 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L158-L205)以有界带词、热迹余项和正谱测度排除低能谱。把结论指定给唯一平面态还用唯一性。

四维沿一条翻倍路径的总差 \(16F(n^4)-F((2n)^4)\) 依次含权重 \(8,4,2,1\) 的四项非负 \(h_i\)。这里 \(-\log p\) 只对应最后一项。各向同性只认边长多重集，不能把先前各项替换成最后一项。一个代数检验是取完全对称的 \(Z(\ell)=1+e^{-c\prod_i\ell_i}\)，每一方向均是二态正转移迹。当 \(cn^4\) 大时最后项约 \(2e^{-8cn^4}\)，首项约 \(2e^{-cn^4}\)。可见单靠轴对称和正迹连固定倍数反推都不成立。此例只检验这些公理。[既有四维总差推导](../odd-band/PURITY.md)已给出 3740 的系数。

普通 Wilson 转移的依据是 [Lüscher 原稿命题 1、2](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7)。[原项目 Wilson 定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)核对了逐面计数、乘积 Haar 与立方体上的对称。矩形的轴互换另由重标所有链路与面得到。纯规范转移中，半磁权夹住逐边正电卷积并限制到 Gauss 不变子空间。积分时间链给相应投影，闭合时间即物理迹。紧空间的连续核是 Hilbert–Schmidt，本文各迹的幂至少为二。沿两个方向的幂和比较另用 [Sakai–Iwata 定理 1 式 (244)–(246)](https://arxiv.org/pdf/1605.00019#page=22)，可数谱由截断归一后取极限，也可用[独立证明](seed2-proof.md)。这些步骤都未加入中性投影、中心扭转或另选的各盒基态归一。

## 只改前段整数

沿用[现有增长证明](../adaptive-seed/GROWTH.md)的 \(F_s(r)=(1+r^s)/(1+r)^s,\ g_s(x)=-\log F_s(e^{-x})\)。这里 \(s=L/n_L,\ Q_s=Z(L)/Z(n_L)^s\)，两圆对应同一当前空间。若 \(Q_s\ge F_s(e^{-x})\)，记 \(y=sx\)。在同一空间、长圆仍为 \(L\) 时，短圆可从 \(n\) 增到任意整数 \(n'\in[n,L)\) 而保留 \(y\)。确实取实际 \(Q_s=F_s(r_*)\)，则 \(a=n'/n\) 阶和至多 \(F_a(r_*)\)，故新矩至少
\[
 F_s(r_*)/F_a(r_*)^{s/a}=F_{s/a}(r_*^a).
\]
这也适用于三轴只长了一根的中间盒。每次换轴只要求待延长的边与当时的长圆同为 \(L\)。

前两行取 \(12\le L<512\) 时 \(n_L=\lfloor(25L+34)/44\rfloor\)，唯一例外是 \(n_{18}=10\)。最初七项为 \(7,8,8,9,9,10,10\)。自 \(512\) 起恢复 \(\lfloor(25L+22)/44\rfloor\)，因此原无穷尾的半格误差原封可用。每次检查 \(n_L\le n_{L+1}\le L\)。第一行经 1500 个单轴外向区间后，\(y_{512}\ge6.8512507991\)，尾部常数 \(c\le6.8306482662\)，下端为 \((y_{512}-c(1+1/512))/512\) 向下舍入。该路径给出充分值，未证明最优。第二行的单弦预算为 \(0.032028/3457\)，[旧 24 个外根](../adaptive-seed/verify.json)的工作上端仍约为预算的 17.75 倍。

## 只另测一根普通空间边

写 \(r(u)=(1-\sqrt{2u-1})/(1+\sqrt{2u-1})\)。第一行在 \(n=7\) 做完第一根轴后得到 \(x_1=3.8761472631\)，即 \(y_1=(12/7)x_1\)。改从 \(n=6\) 做第一根轴，保留未丢弃的分母。由相同的换轴公式，
\[
 Q_{2,\mathrm{new}}
 =\frac{Z(13)/Z(6)^{13/6}}{W^2}
 \ge F_{13/6}(r(p))/W^2.
\]
只需右端至少 \(F_2(e^{-6x_1/7})\)，即可在此矩形把短圆从六步换到七步，接上第一行余下的 1499 次更新。\(p\ge0.90\) 时容许 \(W\) 上端大于 \(0.97725225\)。若只测空间翻倍的 \(U=Z(6,24,12,12)/Z(6,12,12,12)^2\)，对归一谱的幂和用对数凸性给 \(W\le U^{1/12}\)，故 \(U\le0.7587\) 也独立足够。这里要的是侧向纯度**上端**。两条短圆都是真实整数几何，测量只用六步短圆。两项 \(W^{12}\) 所比总格数相同。

## 两次普通温度纯度先换出十步短圆

令 \(w_i=\lambda_i^6/Z(6)\) 降序排列，\(v_i=w_i^2/p\)，则 \(q=\sum_i v_i^2\)。若 \(q\ge q_0>1/2,\ p\ge p_0>0\)，首项满足 \(v_0\ge(1+\sqrt{2q_0-1})/2\)。这是因为 \(v_0\ge q\) 且 \(q\le v_0^2+(1-v_0)^2\)。写 \(u_i=w_i/w_0\) 对 \(i>0\)，有
\[
 \sum_{i>0}u_i^2\le B=r(q_0),\qquad
 \sum_{i>0}u_i\le A=\sqrt{(1+B)/p_0}-1.
\]
对任意整数 \(6<n<12\)，令 \(b=n/6\)，Hölder 给出
\[
 D=A^{2-b}B^{b-1},\quad
 Q_{2/b}=\frac{Z(12)}{Z(n)^{2/b}}
 =\frac{1+\sum u_i^2}{(1+\sum u_i^b)^{2/b}}
 \ \ge\ (1+D)^{-2/b}.
\]
此处把分子降到一即可。给定任意 \(p_0>0\)，当 \(q_0\uparrow1\) 该界趋于一。故旧单轴四分之一障碍对先换短圆的路线消失。这不从 \(p\) 单独推出冷端信息，两态谱已有 \(q=1-(1-p)^2/(2p^2)\) 取等例，适用于 \(p>1/2\)。

第四行用 \(n=10,\ b=5/3,\ (p_0,q_0)=(0.20,0.9999)\)。此时
\[
 -\log Q_{6/5}\le0.001746740
 <0.001832584<g_{6/5}(-(5/3)\log r(0.954)).
\]
所以可用 \(y_{12}=-2\log r(0.954)\) 初始化。这里的 0.954 仅用于给十步矩设比较值，实际六步输入仍是 0.20。取 \(12\le L<256\) 时 \(n_L=\max(10,\lfloor(25L+34)/44\rfloor)\)，此后恢复原取整。732 次单轴检查后 \(y_{256}\ge9.2870127720,\ c\le5.9697605152\)。

**压力的实测缺口。** [同一 \(12^3,\ \beta=2.299188\) 的普通六步缝合](../../../../scalar/mixed_paired_cold_absolute.md)给 \(p\) 点估计 0.6130，工作区间 \([0.20549,1]\)。[原压力梯](../../../../scalar/mixed_paired_pressure_ladder.md)测的是六、十二步之差随耦合的变化。[三圆实验](../../../../scalar/mixed_paired_half_box.md)是 \(6^3\) 的三、六、十二步。三者均未给本表同一 \(12^3\) 的 \(q\) 下端或 \(W\) 上端。以 Wilson 半迹面均值 \(\bar P\) 表示，从 \(\beta=0\) 积分时
\[
 -\log q=248832\int_0^\beta
   (\langle\bar P\rangle_{12}-\langle\bar P\rangle_{24})\,d\beta'.
\]
因此 \(q\ge0.9999\) 要求右侧不含系数的有符号积分至多约 \(4.0190\,10^{-10}\)。这项额外压力精度很高。统计工作区间也不能直接替代严格下端。即使单个耦合通过，指定连续相仍需细化族上同一有界物理尺度的种子、正确限序及[稠密局域词和真空匹配](seed2-proof.md)。

## 最小复算

在项目根目录使用带断言的 Python，关闭字节码写入。下段只在独立进程内替换尺寸函数，沿用[现有区间验证器](../adaptive-seed/seed.py)，不写数据文件。

~~~python
import runpy
d = runpy.run_path('math_tools/handoffs/2026-12-03/adaptive-seed/seed.py')
f, orig, I, g, odds = [d[k] for k in ('propagate', 'n', 'I', 'g', 'odds')]
assert __debug__ and f.__globals__ is d['axis'].__globals__

def early(L):
    if L >= 512:
        return orig(L)
    return 10 if L == 18 else (25*L+34)//44

f.__globals__['n'] = early
print(f(12, 512, p='.937995'))
print(f(12, 512, C='.032028'))
x0 = -I(7)/6*odds(I('.937995')).ln()
x1 = d['axis'](12, I(x0.low))
assert x1.low == I('3.8761472631').low
goal = g(I(2), x1*6/7)
cost = g(I(13)/6, -odds(I('.90')).ln())
assert ((goal-cost)/2).exp().low > I('.97725').high
assert ((goal-cost)*6).exp().low > I('.7587').high

B = odds(I('.9999'))
A = ((1+B)/I('.20')).sqrt()-1
b = I(5)/3
D = A.power(2-b)*B.power(b-1)
assert ((1+D).ln()*2/b).high < I('.001746740').low
assert g(I(6)/5, -b*odds(I('.954')).ln()).low > I('.001832584').high
f.__globals__['n'] = lambda L: orig(L) if L >= 256 else max(10, (25*L+34)//44)
print(f(12, 256, p='.954'))
~~~
