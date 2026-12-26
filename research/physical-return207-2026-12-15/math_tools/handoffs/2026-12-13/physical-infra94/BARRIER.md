# 顶层可逐面修改，保留通常 Wilson 的全部矩形极限

[HARD](HARD.md) 用任一保持旗库存的启动。这里再核对实际启动的一个细节，
去掉额外站点变量，得到更一般且证明更短的版本。
上游假设与该文相同，固定的是十月真实的 Pass.Circle 和共同队伍。

## 1　任意远离单位的减重

仍记 \(b=b_N,\ t=t_N,\ \beta=B^0_{N,p}+s\)。
在同一格上，任取可测类函数 \(h_N\)，满足
\[
  0\le h_N\le1,\quad h_N(g^{-1})=h_N(g),\qquad
                    h_N(g)=1\quad(q(g)\le t).                             \tag{1}
\]
在全部面、全部形状用同一函数。记
\[
           Z_T^h=\int\prod_P\left(e^{-\beta s(U_P)}h_N(U_P)\right)dU .      \tag{2}
\]
则 [HARD (2)–(3)](HARD.md) 中 \(Z^0\) 可以全换成 \(Z^h\)，
且误差对 (1) 的选择一致。特别是

* 任取逐面硬阈值 \(t\le t'\le2\)，允许 \(t'\) 随 \(N,p\) 改变。
* 任取约束掉非恒等分支、中心外的大曲率区、任意固定 Haar 可测的远区。
* 允许取光滑紧支面权，例见 [WARD 第 2 节](WARD.md)。
  它只有面势，在原格距和原裸参数读出，无 Ward 边界项。

若读裸导数则在每个固定 \(N,p\) 保持 \(h_N\) 与 \(s\) 无关。
仅就配分而言，(1) 可以任意随 \(s\) 改变，在每个 \(s\) 上仍共用一个 \(h_N\)。
只同一格的体积密度**差**传递，不比较各自的裸真空标量。

## 2　核对库存边缘，不能仅用最终标旗许可

一般的 UsesFinal 只给支集内边及支集内的旗值。
单凭某点在库存中，不能读出触及它的每张面的曲率。
在本处所用原启动，非零强制活动有如下额外性质。若支集为 \(P_i\)，
库存为 \(I_i\)，则
\[
        K_i(U)\ne0\quad\Longrightarrow\quad
          \bigcup_{x\in I_i}\{y:\operatorname{sep}(x,y)\le 2B\}
                                                     \subseteq P_i.         \tag{3}
\]
这里 \(B\ge1\) 是原预算整半径，不是裸强度。以下均引同一十月提交。

1. [FullVolume/Table/Whiz.lean 24–45](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Table/Whiz.lean#L24-L45)
   的 Top、Circle.receives 对带中的每个强度直接给 Tent.launch 的 Row。
   [FullVolume/Rise/Lemon.lean 24–37](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rise/Lemon.lean#L24-L37)
   明取 fromTop 作用于 Planned.Port.pot 和 kettle，
   即 [原字典与载荷](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Planned/RECIPE_STARTUP_PORT/Layout.lean#L26-L30)。
2. [Extra/WILSON_STARTUP/Labels.lean 57–82](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Labels.lean#L57-L82)
   中，原 forced 非零必通过 lives，从而支集等于库存的 region。
   [Packets.lean 20–24](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Packets.lean#L20-L24)
   恰将 region 定为 (3) 左边所述的邻域并。
3. [fromTop](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Progress/DIRECTED_RECIPE/Recipe.lean#L65-L67)
   的 [finish](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Progress/DIRECTED_RECIPE/Batch.lean#L37-L44)
   先 [widen](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Progress/DIRECTED_RECIPE/Shelves.lean#L139-L163)，
   原强制系数在新地址上保留同一支集和库存，其余补零。
   再用 [Ovens/Coffee.lean 49–78](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Ovens/Coffee.lean#L49-L78)
   的 fused。库存 plot 为左标签库存并，支集 skin 含全部左支集。
   solid 非零要求每个左项非零，所以逐项 (3) 传到最终强制活动。

特别地，任何触及 \(I_i\) 的单位面的全部边都可在 \(P_i\) 内读取。
给每个最终强制活动乘上
\[
                 \prod_{\partial P\ {\rm 的四角}\ \subseteq I_i}
                                                       h_N(U_P).           \tag{4}
\]
即使 \(K_i\) 恒零，(4) 也只读本支集，保规变、保指标置换、不增预算。
任一有非零原值的相容项中，若 \(h_N(U_P)\ne1\)，则该面四角都带旗。
任选一角，从库存恰覆盖取其唯一标签。由 (3)，其余三角都在同一支集，
由 eligible 又都在同一库存。故 (4) 在各标签上恰给所需的全体面乘积。
从而有 [HARD 第 2 节](HARD.md) 同一队伍内的准入和式 (5)，
对全部 (1) 一致。

## 3　转到全部形状

先以 \(h_\star=\max(h_N,e^{-Hb})\) 代替 \(h_N\)，固定 \(Hc_G>20\)。
顶层单边对数比增量至多 \(6Hb\)。所有顶层局部小区内改价为零，
若修改边只触及好面且修改后仍好，则新旧代价差为零。
近邻矩形转移自伴，几乎处处严格正，核有依格的正下界。
[HARD 第 4–5 节](HARD.md) 的证明现在无需站点比特及其熵项，
仍在 BRIDGE 和四分之一熵式用符号算子，在 DROP 取偶步。
因此已有 \(Z^{h_\star}\) 的矩形结论。每层标记、邻域和
[PLANES (P1)–(P8)](../physical-real89/PLANES.md)
只用了公共 \(H\) 及原预算，故沿任意 \(h_N\) 序列同样成立。

最后用 [WARD (1)](WARD.md)，对指定面取
\(f(g)=1-h_N(g)/h_\star(g)\)。因 \(h_\star f\le e^{-Hb}\)，
\[
       0\le1-\frac{Z_T^h}{Z_T^{h_\star}}
        \le \sum_P\mathbf E_{h_\star} f(U_P)
        \le C V b^{32D}e^{-Hb}=o(1).
\]
这里与 HARD 一样 \(V\) 是格点数，\(D=\dim G\)，正紧物理形状上
\(V=O(d_N^4)\)。沿序列成立即对选择一致。
此证法取消了对中间站点变量的依赖，仍用同一组纸面上游估计。
