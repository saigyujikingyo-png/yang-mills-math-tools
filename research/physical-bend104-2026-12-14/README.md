# 第 104 轮　小盒的物理导数与低温短圆的条件检验

**本轮尚未证明质量间隙。** 对三维非交换单李代数，在原构造的纸面输入下，两个可直接在热圆上定义的量随物理盒加倍而严格减小。证明适用于足够小的物理盒。另一端，充分大的盒只需逐层通过四项检验之一。两段之间缺一条沿真实原作用的估计。以下说明几种预算为什么仍须分开。

## 1　固定物理形状后取两层极限

沿用[同一相与整表要求](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)。空间三边为 \(u(4,8,32)\)，时间为 \(tu\)，\(F(t)\) 是按同一全无限体积密度减去体积项的普通配分，\(F^{1/2}(t)\) 在最长空间轴上插半周期平移。令 \(S=\log F\)，
\[
 b=-\log(F^{1/2}(1)/F(1)),\qquad
 J=(S(1)+S(32))/2-S(33/2).
\]
\(J\) 正是[第 102 轮](math_tools/handoffs/2026-12-14/physical-stiff102/README.md)所需的负对数亲和度。各项使用同一裸历史、热表和完整的动量重数。令 \(H=\log(1/u)\)，\(\ell=\log H\)。

在[第 89 至 91 轮的原构造输入](math_tools/handoffs/2026-12-13/physical-renorm91/SOURCES.md)下，[小盒稿](math_tools/handoffs/2026-12-14/physical-curvature104/README.md)给出首个非阿贝尔修正。对 \(D=\dim G=3\) 的非交换单李代数，两项在固定比例的小盒上都低于文内同总裸值的紧 \(U(1)^3\) 对照。仅有函数值的首项还比较不了相邻两层。记 \(f_i(H)=i(u)\)，\(i=b,J\)。本卷 [RETURN (59)–(61)](math_tools/handoffs/2026-12-14/physical-bend104/RETURN.md) 得到
\[
 f_i^{(j)}(H)=
 \frac{4(-1)^{j-1}(j-1)!\Delta_i}{H^j\ell^2}
 (1+O(\ell^{-1})),\qquad
 i(u)-i(2u)=\frac{4\Delta_i\log2}{H\ell^2}(1+O(\ell^{-1})).
\]
其中 \(0.857<\Delta_b<1.105,\ 0.460<\Delta_J<0.640\)。通常的解析宽度给 \(1\le j\le3\)，用[独立核对的宽度估计](math_tools/handoffs/2026-12-14/physical-returnaudit104/WIDTH.md)可至八阶。\(D>3\) 时这里仅有 \(O(H^{-j-\eta})\) 的导数界。小盒稿的变时长比较还出现交叉，故不能把固定比例的比较沿时间任意延长。

**为何可在原群上求导。** [先行的导数稿](math_tools/handoffs/2026-12-14/physical-firstaudit104/README.md)使用额外覆盖群。[FOLD (43)–(53)](math_tools/handoffs/2026-12-14/physical-bend104/FOLD.md) 直接比较同一运行的长、短盒。用空间分开的完整带阻断条件依赖，先在粗的中间格上固定每个拟提升的场。[RETURN (54)](math_tools/handoffs/2026-12-14/physical-bend104/RETURN.md) 再把积分精度传到边长为 \(H^\delta\) 量级的中间格。后一层只保证积分，未把任意条件值视为典型场。[MIRROR (62)–(64)](math_tools/handoffs/2026-12-14/physical-bend104/MIRROR.md) 以整带次序反转代替四点交比，保留带内次序。亲和度是一个正算子幂的迹除以原环积分，密度有零点仍成立。参阅[整层审计](math_tools/handoffs/2026-12-14/physical-walltest104/README.md)和[导数复核、双向熵与五节点检验](math_tools/handoffs/2026-12-14/physical-returnaudit104/README.md)。

## 2　沿 \(u_n=2^n u_0\) 在低温端需要什么

以 \(F(t)=e^{ta}K(t)\) 定义真空归一的全热迹 \(K\)。令
\[
 L(t)=F(t)^2/F(2t),\quad h(t)=F(t)-F^{1/2}(t),\quad
 H_{\rm sh}(t)=L(t)h(t)/F(t),\quad
 U=L(1)\big[1-F(3/2)^2/(F(1)F(2))\big].
\]
在[整数稿](math_tools/handoffs/2026-12-14/physical-integer104/README.md)所列四轴正谱、整动量、共同压强和相传递条件下，**每个充分晚的尺度任选一项成立**即可。
\[
 U\le .13001,\quad H_{\rm sh}(1)\le .2001,\quad
 H_{\rm sh}(2)\le .002592,\quad h(2)\le .0026 .
\]
前三项对共同的时间线性项不敏感，最后一项要付真实的体积归一。这给出严格有限初值、各指定支撑相的共同正隙及原盒的次立方热上端。特别是 \(U\) 的这一版本无需再假设平均趋零。

若只测一次，见[单次稿](math_tools/handoffs/2026-12-14/physical-ladder104/README.md)、[独立审稿](math_tools/handoffs/2026-12-14/physical-ladderaudit104/README.md)和 [BOOST](math_tools/handoffs/2026-12-14/physical-ladderaudit104/BOOST.md)。最强版本为 \(U\le c K(1)^{-2.83}\)，使用[三角形估计](math_tools/handoffs/2026-12-14/physical-ladderaudit104/TRIANGLE.md)。其中 \(c>0\) 尚未给出可用数值。没有证据允许把逐层的固定数 .13001 当成单次门槛。

[有限覆盖与磁通量](math_tools/handoffs/2026-12-14/physical-atlas104/README.md)和[覆盖审计](math_tools/handoffs/2026-12-14/physical-coveraudit104/README.md)单列了跨群移用的额外输入。对实长边，[磁通量复核 (F25)–(F26)](math_tools/handoffs/2026-12-14/physical-fluxcheck104/README.md)在一个方向 \(u\) 足够小时给穿过 \(ua\) 面的非零提升磁通量能量下界 \(\eta \min(a/u,\exp[\theta(\log\ell)^2])b'/u^2\)，其中长边 \(a,b'\ge C_0u,\ 0<\theta<2\)。这只约束指定通量，对中性谱仍须另证。

## 3　裸格上两种对数的来源

* [FIELD](math_tools/handoffs/2026-12-14/physical-bend104/FIELD.md)、[FILTER](math_tools/handoffs/2026-12-14/physical-bend104/FILTER.md)、[FRAME](math_tools/handoffs/2026-12-14/physical-bend104/FRAME.md)、[COMPARE](math_tools/handoffs/2026-12-14/physical-bend104/COMPARE.md)、[SYMBOL](math_tools/handoffs/2026-12-14/physical-bend104/SYMBOL.md) 给完整四维普通圆上共同标架的曲率响应极限。用余闭二形式，方差的首系数为 \((1+\sqrt{\xi\xi'})\kappa(c,c')/(16\pi^2)\) 乘面权内积。这里 \(\kappa(c,c)=-\operatorname{tr}\operatorname{ad}_c^2\)。交换群给零，但加纵向场能改变系数，故不从该量读取刚度。
* [FLUX](math_tools/handoffs/2026-12-14/physical-bend104/FLUX.md)、[SLICE](math_tools/handoffs/2026-12-14/physical-bend104/SLICE.md)、[HESSIAN](math_tools/handoffs/2026-12-14/physical-bend104/HESSIAN.md)、[LOOPS](math_tools/handoffs/2026-12-14/physical-bend104/LOOPS.md)、[SPIN](math_tools/handoffs/2026-12-14/physical-bend104/SPIN.md) 用给定的四维盒皮切边直接改变作用。[独立重算](math_tools/handoffs/2026-12-14/physical-boxaudit104/README.md) 得到 \(B_R=F_R''(0)/(1+1/R)^2\) 的同裸值差
\[
       B_{2R}-B_R=-11\kappa(c,c)\log2/(24\pi^2)
          +O(R^{-2/3}\log(2R)+R^4/\beta)
\]
在 \(\beta\ge C_0(2R)^4\) 下成立。\(F_R\) 在此是给定盒皮的负对数配分，与上面的普通热迹不同。此估计覆盖的格步厚度对应于趋零的物理宽度。
* [FREQUENCY](math_tools/handoffs/2026-12-14/physical-bend104/FREQUENCY.md) 从频率表独立算二次型。单位四元数基本表示的 \(R=128\) 档与上一档的对数斜率约为 −0.39504，其中接触项约 −0.02215。有限阶数值只用于检查方向、重数和离散修正。

## 4　复算与反向检验

从项目或解包根运行以下命令。主入口需 Python、NumPy、SciPy。各卷入口见各自说明，均可离线使用。

```sh
cd math_tools/handoffs/2026-12-14/physical-bend104
OPENBLAS_NUM_THREADS=1 python3 -B check.py --full
for directory in ../physical-*104
do
  (cd "$directory" && OPENBLAS_NUM_THREADS=1 python3 -B check.py) || exit 1
done
```

主入口另核带零点的 265 个正环、原 265 阶段 24 个旧根、跨尺度体积消去和前差分余量。独立卷保留单侧积分可能失败、四个实节点不足和不允许逐场化的反向对照。[来源、固定版本与核验范围](math_tools/handoffs/2026-12-14/physical-bend104/SOURCES.md)列明所用外部材料。没有新生产链。全部新物理证明待外部逐项复核，原格两种实验不能支付第 2 节的低温输入。
