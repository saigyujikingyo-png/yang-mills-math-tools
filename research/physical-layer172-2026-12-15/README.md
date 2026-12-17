# 第 172 轮　分层标架压低双份交换的面积指数

2026-12-17。接 [第 171 轮](math_tools/handoffs/2026-12-15/physical-bath171/README.md) 与 [共同归一化](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)。新增结果只涉及辅助时间。原四维各向同性基本表示 \(SU(2)\) Wilson、正边概率 Haar、单位三球、每正向面一次、半迹实部。四边均为 \(L\)，\(8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。没有新增生产链。

## 交换时间缩到哪一步

对实际固定中央色 \(T=K_{\diamond,C}\) 以及每轮各对独立抽色或同一固定色、均匀重配的偶数份 \(T_n\)，给头两份取反的任意逐场有界有限列 \(v\)，存在
\[
 D_\beta=L^3\beta^{-1/4}\exp[O((1+\log(1+\log\beta))^2)]
           =L^3\beta^{-1/4+o(1)}
\]
使得当 \(m\ge\exp(C D_\beta)\) 时
\[
 \langle v,T_n^m v\rangle
    \le C\left(e^{-cV/\beta^4}+m^{-\zeta}\right)\|v\|_\infty^2,\qquad\zeta>0 .
\]
常数不随份数和列数增长。指数尾调用 [NV39](math_tools/handoffs/2026-12-15/physical-stable172/FOUR.md) 及所列 DA、F、DF 无源输入。只有 [ES75](math_tools/handoffs/2026-12-15/physical-spin172/TAIL.md) 的单盒概率时改付任意固定的 \(O_A(\beta^{-A})\)。原核始终按每对同名边保持作用和。证明中用的半移、选规、姿态旋转、增设内壁和补偿流均不额外加进真实更新。

* [LY1–9](math_tools/handoffs/2026-12-15/physical-layer172/REFINE.md) 在散度坐标失败的盒内另抽较细的壁，任意旧壁用逐层径向延拓接入。每一代的角选择和临时试验规都有实际归一。
* [LY10–16](math_tools/handoffs/2026-12-15/physical-layer172/BAND.md) 对四条小角边作同一旋转，用两个符号和同时消去面价与内点散度价的一阶变化。三次余项和硬切边在 \(d\approx\beta^{1/4}\) 用同一张四次矩表。新增壁按父盒均摊后才取幂。
* [LY17–24](math_tools/handoffs/2026-12-15/physical-layer172/RETURN.md) 反向积分只展开实际碰到过渡带的子树，逐层固定交界点后积自由点，沿原总作用壳补偿。原谱只有弱式上界，保留逐场上确界和极稀壳误差。
* [诺特 NV1–71](math_tools/handoffs/2026-12-15/physical-stable172/README.md) 给轨道三次矩的熵倾斜、临界四次矩及另一组递归尺度。[EX 爱因斯坦 ES1–100](math_tools/handoffs/2026-12-15/physical-spin172/README.md) 从三次矩、四次矩单层逐档到共用网移的多层证明。[主控方案专项复核](math_tools/handoffs/2026-12-15/physical-spin172/REVIEW.md) 和 [NV 审计](math_tools/handoffs/2026-12-15/physical-stable172/AUDIT.md) 独核选址和旧壁条件。

[普通 S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 无界支仍在同一历史空间 \(u(4,8,32)\) 取 \(X=K_j(1)^2/K_j(2)\to\infty,\ X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，用 \(La_{\rm lat}=16u,\ u=2^j u_0\)。先定有限物理前缀和精度，再在充分晚参考外盒内取充分细相容格，随后扩外盒、增长物理层。指定相、完整 Gauss 热迹和标记不变。对 [CF1](math_tools/handoffs/2026-12-15/physical-clock160/README.md) 同一硬号，\(\Gamma_m^{(n)}\) 仍是保原序减换序。这类读数全部适用上式。由 LY24 与 [EX96](math_tools/handoffs/2026-12-15/physical-press169/TRIPLE.md)，辅助扩散首次四分之一失配 \(m_A\) 现满足
\[
            c X L^2\log X\le m_A\le\exp(CD_\beta).
\]
上端把第 171 轮的整面积对数压为真次面积。两端仍相距很远。

## 首次失配与额外份数

[狄拉克 TT1–91](math_tools/handoffs/2026-12-15/physical-trace172/README.md) 给出
\[
 1-\Gamma_{m_A}^{(n)}\ \ge\ c\,\mathcal D_{m_A}(Jh)
               \ \ge\ \frac{c'}{1+m_A d_*/(n-1)} .
\]
这里 \(h=e_A,\ Jh=h(U_1)-h(U_2)\)。\(n-1\ge C\min(V,m_A d_*)\) 是充分条件，体积档用 [RT36](math_tools/handoffs/2026-12-15/physical-return171/TIME.md)。各档另列以便对照。

| 所用输入 | \(d_*\) |
|---|---|
| 原力及指定面联合尾，TT20–36 | \(\beta^{-3/2}\) |
| 另加 [TT73](math_tools/handoffs/2026-12-15/physical-trace172/FRAME.md) 的指定闭盒标架失败联合尾 | \(\beta^{-2}(1+\log\beta)^{80001}\) |
| 再加 [TT82](math_tools/handoffs/2026-12-15/physical-trace172/ALIGN.md) 的各级轨道三次矩联合尾 | \(\beta^{-2}(1+\log\beta)^2\) |

只看固定两份，[TT69–71](math_tools/handoffs/2026-12-15/physical-trace172/LAYER.md) 仍须检验真实改号路径上总作用相对起点的最大偏移是否有固定正概率在 \(R L^2\) 内。增大辅助时长不能自动代付。另有 [TT44–50](math_tools/handoffs/2026-12-15/physical-trace172/CUBE.md) 的局部真热浴比较。既未排除 [第 169 轮](math_tools/handoffs/2026-12-15/physical-quarter169/SLOW.md) 留下的极慢标量支，也没有证明 \(X_nJ_n=O(1)\)、\(b_n\to0\)、单尺度 32 或物理质量隙。

## 复算与物理边界

在本目录及上面三路目录各运行一次

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[主控复算](math_tools/handoffs/2026-12-15/physical-layer172/check.py) 核 129 张尺度表、8,256 个细分指数、2,652 个整数偏移、126 级概率对照及 5,952 个四元数群反向换元。二元混合端的反向积分可为 \(33/25\)，不能直接取一。Lean 使用只读缓存，覆盖有限代数，不覆盖格点原场解析和历史量词。

* 紧致 \(U(1)\) 的梯度角纤维和 \(S^3\) 上不同，未把原角向扫描比较搬过去。即使短波上能耦合三色 Maxwell，方盒 \(x=Y\) 的 \(YE=2\pi\) 在固定 \(Y\) 再送 \(x\to\infty\) 变为零。三色自由高斯亦允许四路正交旋转，旋转费用小本身不鉴别物理正隙。
* 伴随费米子或热边界超对称物质改变条件律和原力。未由纯规范上界推断 Banks–Zaks 或热边界共形窗口。也未从等长四圆推出横宽发散而 \(Z=Z_c\) 固定的三维 Ising 临界行为。
* 真实非交换余项按三次绝对值收费，保留曲率和大角例外。没有用辅助钟中裸格 \(O(\beta^{-1})\) 量充当物理质量。下一道问题是固定两份的保和条件能否在真 \(m_A\) 内捕获实际失配，或进一步压低整个交换过程的上端。
