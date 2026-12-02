# 阶段二十四　先取格距极限还是先加长求和时间

在自由、各向同性 Wilson 传播子的二次展开中，轴向空间动量 \(k\) 的零质量极点能量是
\[
 \kappa_a(k)=\frac{2}{a}\operatorname{arsinh}\!\left(\sin\frac{ak}{2}\right)
   = k-\frac{a^2k^3}{12}+O(a^4k^5),\qquad 0<ak\le\pi.
\]
这是把 \(p_0=i\omega\) 代入 \(\hat p^2=0\) 得到的。它给出构造固定物理块求和时一个精确可算的截断效应。这里用的是自由格点核的轴向极点，实际相互作用的迹场谱底需要独立求解。[Meyer，Wilson 传播子的式 2.11–2.13](https://arxiv.org/pdf/0904.1806#page=4) · [原始格距与物理边长的匹配接口](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L45)

对任意能量 \(\omega\) 定义 \(s_a=4[\sinh^2(a\omega/2)-\sin^2(ak/2)]/a^2\)。在这一个传播子中，加一个质量平方 \(s\ge0\) 的极点有 \(s_a=s\)。设 \(\ell=b a\)，\(v=\cosh(a\kappa_a)\)，\(T_b\) 为第一类 Chebyshev 多项式，则
\[
 s_{\ell,a}:=\frac{2}{\ell^2}[\cosh(\ell\omega)-\cosh(\ell\kappa_a)]
 =\frac{2}{\ell^2}\!\left[T_b(v+a^2s_a/2)-T_b(v)\right]
 \ge \frac{\sinh(b a\kappa_a)}{b\sinh(a\kappa_a)}\,s_a,\quad s_a\ge0.
\]
最后一步来自 \(T_b\) 在 \([1,\infty)\) 的凸性和导数。保持 \(\ell,k\) 固定时，前因子趋向连续推导中出现的 \(\sinh(k\ell)/(k\ell)\)。它说明自由离散时间的正求和核在逐次分块下如何变换，且任意整数块厚都有同一闭式。[连续物理块求和](ward.md) · [Chebyshev 与直接极点对照](../test_physical.py)

更一般地，写 \(w_j(q)=\sinh(jq)/\sinh(q)=\sum_{h=0}^{j-1}e^{(j-1-2h)q}\)。对 \(q\ge q'\ge0\)，有 \(1\le w_j(q)/w_j(q')\le e^{(j-1)(q-q')}\)。单调性由配成的双曲余弦项可知，上界逐项成立。因此只要关联值非负，对任意其余动力学，上限 \(J\) 以内两种权重产生的正和相差至多因子 \(\exp[(J-1)\ell(k-\kappa_a)]\)。这是对权重选择的误差界，并未对相互作用的能谱作树级假设。

本轮模拟取 \(k\ell=2\pi/3\)。下表列出一个以自由零质量极点传播时，直接用连续光锥补偿会遗留的指数因子。该列想定传播 32 个物理步，实测时间盒只覆盖前几个步。

| 每块格数 \(b\) | \(\kappa_a\ell\) | \(e^{32\ell(k-\kappa_a)}\) |
|---:|---:|---:|
| 2 | 1.924847 | 227.1 |
| 3 | 2.014082 | 13.07 |
| 4 | 2.048106 | 4.40 |
| 8 | 2.082534 | 1.46 |
| 16 | 2.091411 | 1.10 |

在固定 \(J\) 先取 \(a\downarrow0\) 时，这项偏差消失。如果两个极限一起推进，这个基准需要 \(J(a)(a/\ell)^2\to0\) 才能使累计光锥指数偏差趋零。用 \(\kappa_a\) 可在自由基准上精确消去偏差，仍须另控相互作用、自旋与场匹配。证明路径因而可固定一组有限物理时刻，先对真实 Wilson 族取得界，再向大 \(J\) 传递；这一顺序和评估组的提取定理相容。下一项解析检验是对实际重整化后的混合核，估计相对误差能否在增长的物理时间窗内保持可控。[极点脚本](ward_blocks.py) · [实测和可解基准图](physical-results.png)
