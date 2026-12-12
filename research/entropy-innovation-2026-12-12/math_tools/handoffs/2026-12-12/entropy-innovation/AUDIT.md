# 同一群、荷窗、两条缝和极限的核查

## 第 51 轮的三项

逐式核查的固定对象为 [WINDOW](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10/math_tools/handoffs/2026-12-10/charge-window/WINDOW.md)、[SPATIAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10/math_tools/handoffs/2026-12-10/charge-window/SPATIAL.md)、[CIRCLE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10/math_tools/handoffs/2026-12-10/charge-window/CIRCLE.md)。它们使用基本表示 \(SU(2)\) 的 Bessel 系数。下列检查不把这些系数移给别的群。

* (2) 在 \(b\ge192\)、\(s=9/8\) 下，小耦合部分的 \(1/1189\) 足够。大耦合分界 \(n=6\beta\)，低组导数下端 \(1/7\) 对 \(\beta\ge32\) 成立。高组每项 \(L_n(s\beta)\ge48\beta/11>136\)。令 \(j=\lceil b/272\rceil\)，有 \(j/b\le1/136\) 且 \(6/136-(1/2-3/272)/9<-1/100\)。用荷标签的正事件做并集，\(s^{-7}<1/2\) 且 \(192(1/100-1/1200)>1\)。按两个最高值各自归一后，两差都在 \([0,\Delta I]\) 内，故总差范数至多 \(\Delta\)。不需多乘二。
* (5) 磁权截断得 \(rH\le\widetilde H\le H\)，动能逆得 \(rD\le\widetilde D\le r^{-1}D\)，\(r=(1-\xi)^b\)。规范投影后按同一个分母排序，谱比误差至多 \(1-r^3\le3b\xi\)。两项误差各至多 \(1/(64N)\)，故原比至多 \(1-11/(32N)\)。这里要统计完整正惯性。只在一组低维试词检验第二方向，最多能否决给出的阈值。
* (9) \(n=2r\) 时，\(\sum \tilde r_j^r\le1/\tilde p_r\) 来自 \(0\le\tilde r_j\le1\)。于是 \(\sum_{j\ge1}\tilde r_j^{2r}\le\tilde r_1^r(1/\tilde p_r-1)\)。前面的 \((1-\varepsilon)^{-n}\) 要用同一原作用闭圆的迹比较，不能从裸算子范数误差乘无限秩得到。第 51 轮原程序给 \(6^3\) 两档尾项约 \(2.6411\,10^{-10}\) 与 \(3.4928\,10^{-9}\)。仍缺 (5) 在该三维盒及后续格族的完整验收。另见[任意群的树积分和全部中心扇区](GROUPS.md)。

## 第 52 轮双端

[原 SOURCE (S2)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/math_tools/handoffs/2026-12-12/two-cut-gap/SOURCE.md) 的条件链为 \(X\to G\to Y\to Z\)。其中 \(G=\sqrt\beta(X+Y)+\xi\)，\(a=E[Z|X]\)，\(b=E[Z|Y]\)，\(H=E[Z|G]\)，\(h=E[H|X,Y]\)。真实跨缝指数恰消去高斯平方中的 \(X\cdot Y\)。若 \(Z\) 在外弧，换框须连同整个外弧一起做。于是
\[
 E[h|X]=a,\quad \langle b,h\rangle=\|H\|^2,\quad
 \langle a,b\rangle=\|a\|^2,
 \qquad
 4(\|H\|^2-\|h\|^2)+\|2h-a-b\|^2=\|b\|^2-\|a\|^2.
\]
固定 \(w=X+Y\) 时高斯 Hermite 展开对重复微分也有 \(1/\nu!\)。只用每边一次微分须保留其余正项。全端片从 \(0,R/2-4\) 向外移两物理单位，末端为 \((-2,R/2-2)\)，才有 \(Q_4\)。近端两片不是对跖，不能把初值直接认成 \(Q_0\)。

[本次两端的式 (3)](PROOF.md) 以带内 \(U_i\) 为目标。若要用 S2 分解一步，先把移动方向反过来，给定不动的另一片，目标位于对应的源侧。移动的一条缝中，取近源片预测为 \(b\)，远源片预测为 \(a\)，再对不动片积分。于是 \(D-D'=\|b\|^2-\|a\|^2\)。带归一的平方差为
\[
   E(F_i-F_i')^2={2(D-D')\over D(1+\sqrt{D'/D})}.
\]
把每步右侧的 \(D-D'\) 换成上述**两项**之和，可在 (6) 按实测费用直接计账。若对不动片使用投影框架，跨缝规范变换须固定该片，源侧的全部链接同步变换。三片之间须有实际的空白层。双端的同移版和这里的单端分步版不能再相加。热熵不等式控制的是总响应；只下控混合导数的独立办法见 [MIXED](MIXED.md)。

## 第 53、54 轮的量词

[第 53 轮 DENSITY](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2a8a0703b63d47fe25cf44fb37c721deb1033876/research/seam-order-2026-12-12/math_tools/handoffs/2026-12-12/seam-order/DENSITY.md) 要先固定 \(l,A\)，再控制每一层的实奇约束数。球面裁剪及光滑化后的像满足上确界限制；在这一像上应用 Borsuk–Ulam。不能要求原线性单位球全部成员已有同一上确界。每层可选不同零点，望远镜用的是同一个预测 Gram 的对数行列式。比例 \(\theta\) 的层有 \(\lambda^\Phi\ge ca\) 时，因 \(\log(1+2ca)/a\to 2c\)，给 \(2\theta c/l\)。本次的整色或标签方差也要在整个允许集合上检验，只有某个源读到正响应不够。

[第 54 轮 ENTROPY](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md) 的原轴反射判据在 \(0\le\delta<1\) 给 \(3(1-\delta)/C\)。本文的 \(\eta(3-\delta)/C\) 使用附加条件，不能无条件替换原式。若同时可用，分别验前提后取大。两者都把热迹放在同一空间、同一耦合、同一转移上。\(R\) 是物理周期，\(a\) 是裸格距。先固定物理布局，再细化，在原扩盒提取上传混合配对。指定的零测相依赖连续性及满支撑传递，不能从平均值直接选取。

## 核验层次

本轮在已有工作树上用单线程、无字节码方式复跑第 51 至 54 轮四个主入口及 many54。复查 many54 的五项原文件与 uv53 的六十项源散列。第 53 轮的球面截取和第 54 轮的带源构造作为上游纸面输入。没有对原存在性构造或其全部推论独立形式化。新脚本只运行本包独立算法，不依赖其余项目。复跑入口、代码依赖及可反驳范围见[本包说明](README.md)。
