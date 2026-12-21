# 附录 WR　固定空间环面上按幂次缩小非中心窗口

本节强化 [附录 WT](Ward_toron.md) 的（WT1）。空间格型、归一化、整片距离、算子 $T$、首对 $(\lambda,\phi)$、规范平均 $P$ 和中心集 $\mathscr Z$ 均同 WT。记 $d_0(x)=d(x,\mathscr Z)$。除专门标出的参数外，常数只依赖固定的三个空间周期和度量，允许随格型恶化。本节不对空间扩盒给一致性。

## WR.1　结论与尺度

两端是同一平坦片 $B$ 或其规范等价代表，允许 $B$ 随 $\beta$ 变化。取 $\beta\to\infty$、$n=3m$、$m/(\sqrt\beta\log\beta)\to\infty$，固定 $0<\epsilon<1/2$。设 $r\to0$ 且 $\beta r^{48}/\log\beta\to\infty$。对所有充分大的 $\beta$，

$$
 \sup_{\epsilon n\le j\le(1-\epsilon)n}
 \Pr\{d_0(x_j)\ge r\}\le C\exp(-c\sqrt\beta\,r^2).
 \tag{WR1}
$$

特别可取 $r=\beta^{-1/49}$，此时 $\sqrt\beta\,r^2=\beta^{45/98}$。若再有 $\log m=o(\sqrt\beta\,r^2)$，以及 WT.1 转到响应权所需的（V1）、（V3）、（V11），则

$$
 \mu_m\!\left\{\max_{\epsilon n\le j\le(1-\epsilon)n} d_0(x_j)\ge r\right\}\longrightarrow0 .
 \tag{WR2}
$$

$\mu_m$ 为（436）的有限带根测度，此处事件对根不作限制。这个幂次是证明留出的裕量。所得窗口仍远宽于（HF12）中的 $\beta^{-1/2}$，并且每一片接近某个中心规范轨道不保证全柱同一标架可用。

## WR.2　移动禁区的范数估计

令 $r_0=e^{-6S(0)}$，$S$ 如（WT5），$F_s=\{d_0\ge s/2\}$。存在 $s_0>0$、$b>0$，使得对 $0<s\le s_0$、$\beta s^{24}\ge C_0\log\beta$ 和充分大 $\beta$，有

$$
 \lambda\ge r_0-C\beta^{-1/5},\qquad
 \|1_{F_s}T1_{F_s}\|\le r_0-4b s .
 \tag{WR3}
$$

这里 $C_0$ 可取足够大的固定常数。我们给出参数损失，以避免把固定禁区的（WT6）直接套在收缩半径上。

**平坦片与角度。** 记 $\mathscr F=\{A=0\}$。固定格型下有

$$
 d(x,\mathscr F)\le C A(x)^{1/4}.
 \tag{WR4}
$$

只需处理小作用。按 WT.4 的生成树规，余边与三个基本环绕的规定字相差 $O(\sqrt A)$，且三条环绕的虚部 $v_i$ 满足 $|v_i\times v_j|\le C\sqrt A$。若最长者的长度至多 $A^{1/4}$，将三者取为最近中心元。否则取最长者方向为轴，将每个环绕四元数投到由实轴和这条虚轴张成的平面，距离至多 $C\sqrt A/A^{1/4}$，再归一化。所得三元组彼此交换，代入原规定字给出平坦片，因为每个磁面对应的总绕数为零。固定数目的有限字有一致 Lipschitz 界，复原规范即得（WR4）。

对平坦片 $x_0$，取（WT5）的 $\alpha$ 模 $2\pi$ 的最近零代表。$d_0(x_0)\asymp|\alpha|$。一向由环绕的 Lipschitz 性得到，另一向由树规下将三条环绕同时改成最近中心号得到。$k=0$ 项在零附近给出
$g(\sum_i[2-2\cos(\alpha_i/N_i)])\ge c|\alpha|$，
其余项之和光滑且关于 $\alpha\mapsto-\alpha$ 为偶，改变量为 $O(|\alpha|^2)$。离开零附近时（WT5）的严格性与紧性给出统一差距。由同一 Fourier 符号，若 $d_0(x_0)\ge s/3$，则

$$
 R(x_0)\le r_0-c_1s,\qquad
 \lambda_{\min}^{+}(\operatorname{Hess}A(x_0))\ge c_2s^2 .
 \tag{WR5}
$$

这里中性非零频率有固定正下界，带荷频率中只有接近零的扭转频率可能软化。

**定量上界。** 先删除 $A>s^{24}$ 的部分。左右任一乘子被删除时，算子范数至多 $e^{-\beta s^{24}/2}$。对余下集合 $F_s\cap\{A\le s^{24}\}$ 用半径 $O(s^5)$ 的光滑平方分割。可用极大 $s^5$ 分离网，取两倍球上的光滑帽，再按平方和的平方根归一。紧流形的小球体积比较给一致有界的重叠数，且 $\sum_i|d\chi_i|^2\le Cs^{-10}$。沿最短弧积分后，$\sum_i|\chi_i(x)-\chi_i(y)|^2\le Cs^{-10}d(x,y)^2$。因此（WT4）的分割误差至多 $C/(\beta s^{10})$，没有额外网点数。

每个触及余下集合的帽，按（WR4）可选一个距其触点至多 $Cs^6$ 的平坦片 $x_0$，于是 $d_0(x_0)\ge s/3$。在 $x_0$ 的正块 $y$、核块 $u$ 法坐标中，整个帽落在半径 $Cs^5$ 内。记正块为 $H$。在稍大的同阶坐标盒内，$\partial_y^2 A=H+O(s^5)\succeq(1-Cs^3)H$，且 $|\partial_y A(0,u)|\le C|u|^2\le Cs^{10}$。固定 $u$ 后，半径为大常数倍 $s^5$ 的 $y$ 球上向外径向导数在球面严格为正，因为强凸给出的项至少为 $c s^2 s^5$。所以存在内部极小点 $b(u)$，且 $|b(u)|\le Cs^8$。由 $A\ge0$ 及强凸性，

$$
 A(y,u)\ge \tfrac12(1-Cs^3)\langle y-b(u),H(y-b(u))\rangle .
$$

法坐标中的弦距平方至少为坐标差平方乘 $1-Cs^3$，两端体积密度相对其中心值的误差至多 $Cs^3$。电面归一化满足
$z_\beta=(2\pi/\beta)^{D/2}\operatorname{Vol}(M)^{-1}(1+O(\beta^{-1}))$。
这由积球面法坐标下 $1-\cos t=t^2/2+O(t^4)$、雅可比 $1+O(|t|^2)$ 得到，固定小球内以高斯矩估计 $O(\beta |t|^4+|t|^2)$ 的积分，外部为指数量。故用（WT4）的不同势中心高斯比较，统一缩放 $\sqrt{\beta(1-Cs^3)}$，每帽的上界至多 $(1+Cs^3+C/\beta)R(x_0)$。结合（WR5），
$$
 \|1_{F_s}T1_{F_s}\|
 \le r_0-c_1s+C(s^3+\beta^{-1}s^{-10}+e^{-\beta s^{24}/2}).
$$
先减小 $s_0$ 再增大 $\beta$，得（WR3）第二式。

**定量下界。** 在固定中心片法坐标中，把未缩放支撑限制在半径 $C\beta^{-2/5}$ 内。正块取（WT4）的首高斯，按 $\sqrt\beta$ 缩放并在缩放半径 $\beta^{1/10}$ 截断。核方向取宽度 $\beta^{1/10}$ 的归一非负光滑紧支试探，亦指缩放坐标。正块截断损失指数小。核方向自由高斯卷积的 Rayleigh 商损失至多试探梯度平方积分的一半，即 $O(\beta^{-1/5})$，由平移差平方积分即可验证。势的三阶 Taylor 余项乘 $\beta$ 至多 $C\beta^{-1/5}$。核中两点弦距平方与坐标差平方的差也至多为 $C\beta^{-6/5}$，体积误差更小。故非负试探的商至少为 $r_0-C\beta^{-1/5}$。这里可用未投影的 $T$，因其唯一正首函数本就规范不变。

## WR.3　谱阈值与低作用连接

缩小 $s_0$ 使 $a_s=r_0-2bs\ge r_0/2$。设 $\mathcal P_s=1_{[a_s,1]}(T)$。由（WR3），$\lambda-a_s\ge bs$。在（WT7）取指数斜率 $\kappa=c_3s$，$c_3$ 足够小，使权共轭误差至多 $bs$。压缩后的逆范数至多 $1/(bs)$。再用（WT7）的高谱秩界，对某个 $c_4>0$ 有

$$
 \|1_{\{d_0\ge s\}}\mathcal P_s\|
 \le C\beta^{D/4}s^{-1}e^{-c_3\sqrt\beta\,s^2/2}
 \le e^{-c_4\sqrt\beta\,s^2}.
 \tag{WR6}
$$

最后一步在（WR3）允许的全部尺度上一致成立。取 $M_0$ 为固定充分大常数，$G_s=\{d_0\le s,\ A\le M_0/\beta\}$。高谱单位向量可写成 $\psi=Tg$，$\|g\|\le 2/r_0$，故 $\|1_{\{\beta A>M_0\}}\psi\|\le 2e^{-M_0/2}/r_0$。由（WR6），首函数 $\phi$ 在 $G_s$ 内有统一正质量，并由中心对称性均分到八个扇区。这里可固定同一 $M_0$ 和同一 $s_0$。

因此（WT8）–（WT9）在 $s$ 变化时仍给

$$
 \inf_{G_s}\phi\ge\beta^{-C}e^{-C\sqrt\beta s},
 \qquad \inf_{B\in\mathscr F}\phi(B)\ge\beta^{-C}e^{-C\sqrt\beta}.
 \tag{WR7}
$$

具体地，同扇区的低作用连接长度至多 $C(s+\beta^{-1/2})$，沿途作用至多 $C/\beta$。取 $\lceil C'\sqrt\beta s\rceil+2$ 步，逐步球积分与终点规平均的损失和 WT 相同。扇区内首函数的积分由平方质量和 $\|\phi\|_\infty\le C\beta^{D/4}$ 给出负幂下界。所有常数依赖已经固定的 $M_0$ 和格型，未假设 $\phi$ 在各扇区内有统一逐点正下界。

## WR.4　逐级改善端片重叠

从任一平坦端片取 $v_j=K_j(B,\cdot)$，$j\ge1$，记 $p_j=\langle v_j,\phi\rangle/\|v_j\|_2>0$。由 $v_{j+q}=T^qv_j$ 和 $\|T\|=\lambda$，$p_j$ 单调不减。若直接使用初始 $p_1$，在小 $s$ 时需走 $O(\sqrt\beta/s)$ 步。这里用几何序列 $s_i=2^{-i}s_0$ 消除此损失。

设 $s_i$ 满足（WR3）的尺度要求。存在固定 $A_1,A_2,C_q>0$，使 $q=\lceil C_q\sqrt\beta\rceil+2$ 时，对所有 $j\ge 1+(i+1)q$ 均有

$$
 \|(1-\mathcal P_{s_i})v_j\|_2/\|v_j\|_2
   \le e^{-c_5\sqrt\beta s_i},\qquad
 p_j\ge \beta^{-A_1}e^{-A_2\sqrt\beta s_i}.
 \tag{WR8}
$$

证明用归纳。由（WR7）及 $\|v_1\|_2\le C\beta^{D/4}$，可把初始重叠写成 $p_1\ge\beta^{-A_1}e^{-2A_2\sqrt\beta s_0}$，只需 $A_2$ 足够大。假设 $j'\ge 1+iq$ 且已知 $p_{j'}\ge\beta^{-A_1}e^{-2A_2\sqrt\beta s_i}$。取 $k=q$ 或 $q-1$，则
$$
 \frac{\|(1-\mathcal P_{s_i})v_{j'+k}\|_2}{\|v_{j'+k}\|_2}
 \le p_{j'}^{-1}(a_{s_i}/\lambda)^k
 \le \beta^{A_1}\exp(2A_2\sqrt\beta s_i-b k s_i).
$$
取 $b C_q>2A_2+2$ 即得第一式，并同时控制 $j-1$ 时的低谱比例。此处 $\sqrt\beta s_i\gg\log\beta$。归一化后的 $v_j$ 由（WR6）和高谱的低作用界在 $G_{s_i}$ 内有统一正的平方质量。由 $j-1$ 的高谱比例和 $a_{s_i}\ge r_0/2$，$\|v_{j-1}\|_2\le C\|v_j\|_2$，故 $\|v_j\|_\infty\le C\beta^{D/4}\|v_j\|_2$。用 $v_j\ge0$ 和（WR7）得到
$$
 p_j\ge\left(\inf_{G_{s_i}}\phi\right)
       \frac{\|1_{G_{s_i}}v_j\|_2^2}{\|v_j\|_\infty\|v_j\|_2}
 \ge \beta^{-C'} e^{-C''\sqrt\beta s_i}.
$$

$C',C''$ 仅来自（WR7）、高谱质量和核范数，故可先选 $A_1,A_2$ 覆盖它们与初始重叠的常数，最后才选 $C_q$。每一级都重新获得同一组常数，没有累乘指数损失。归纳完成。

## WR.5　恢复同端分母与带根事件

对任一目标半径 $r$，首先取 $s_i\in(r/2,r]$，由（WR6）和（WR8）知
$$
 \|1_{\{d_0\ge r\}}v_j\|_2\le C e^{-c_6\sqrt\beta r^2}\|v_j\|_2.
$$
再选 $s_l\in(\delta r^2/2,\delta r^2]$，其中 $\delta>0$ 固定且 $2A_2\delta<c_6/2$。此级可用，因为 $\beta r^{48}/\log\beta\to\infty$。两次所需级数均为 $O(\log\beta)$，故 $j,n-j\ge\epsilon n$ 时（WR8）一致适用。两端相同或规范等价时，由 WT.5，

$$
 \frac{K_n(B,B)}{\|v_j\|_2\|v_{n-j}\|_2}
 \ge p_jp_{n-j}
 \ge\beta^{-2A_1}e^{-2A_2\delta\sqrt\beta r^2}.
$$

用分子的禁区尾吸收分母损失，得到（WR1）。这里没有假设中心扇区间的全转移谱隙。

最后把 WT.5 的全内区最大距离截断改为从 $r/2$ 到 $r$ 的线性函数，梯度范数至多 $2/r$，支撑概率至多 $Cn e^{-c\sqrt\beta r^2}$，因为 $r/2$ 也满足（WR1）的条件。用同一 Caccioppoli 估计和归一化得到
$$
 \mu_m\left\{\max_{\epsilon n\le j\le(1-\epsilon)n}d_0(x_j)\ge r\right\}
 \le C\beta^4(mV)^{14}(1+r^{-2})n\,e^{-c\sqrt\beta r^2}.
 \tag{WR9}
$$
在（WR2）的附加限序下趋零。固定格型中各整圈的距离到最近中心号至多为 $C d_0(x)$，因而也得到环绕角的同阶窗口。不同端片下，乘积 $p_jp_{n-j}$ 不再给出这样的分母下界。本节没有将该结果延至异端情形、增长空间或变化依赖于全柱的平行颜色标架。
