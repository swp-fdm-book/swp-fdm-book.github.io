---
title: "プログラムコードとパラメタファイル"
icon: Lucide/code
---

書籍中で解説しているプログラムコードとパラメタファイルを [MIT License](https://opensource.org/license/mit) の下で公開します．

**ダウンロード** : [swp-fdm-book-code.zip](./swp-fdm-book-code.zip)


zipファイルには以下のファイルに加えてコンパイルのための `makefile` が格納されています．

<div class="code-list" markdown>

| ファイル名             | ページ     | 内容                                           |
| ---------------------- | ---------- | ---------------------------------------------- |
| | |
| `ch01/fdm_1d.f90`      | `p. 10`    | 1次元差分法コード                              |
| `ch01/fdm_1d.py`       | `p. 15`    | `fdm_1d0.f90`のPython版                        |
| | |
| | |
| `ch02/fdm_psv1.f90`    | `p. 43`    | 2次元P-SVコード                                |
| `ch02/m_psv.f90`       | `p. 54`    | 2次元P-SV計算モジュール（第3章用）             |
| `ch02/fdm_psv2.f90`    | `p. 55`    | モジュール利用版2次元P-SVコード                |
| | |
| | |
| `ch03/fdm_sh1.f90`     | `p. 75`    | 2次元SH計算コード 図3.2(a)                     |
| `ch03/fdm_sh2.f90`     | `p. 75`    | 2次元SH計算コード 図3.2(b)                     |
| `ch03/m_sh.f90`        | `p. 75`    | 2次元SH計算モジュール                          |
| | |
| | |
| `ch04/m_psv.f90`       | `p. 94`    | 2次元P-SV計算モジュール                        |
| `ch04/fdm_psv.f90`     | `p. 94`    | 2次元P-SV計算コード本体                        |
| | |
| | |
| `ch05/m_psv.f90`       | `p.117`    | 2次元P-SV計算モジュール 震源実装               |
| `ch05/fdm_psv1.f90`    | `p.117`    | 2次元P-SV計算コード本体 震源実装               |
| `ch05/fdm_psv2.f90`    | `p.120`    | 2次元P-SV計算コード本体 膨張回転震源           |
| | |
| | |
| `ch06/m_psv1.f90`      | `p.130`    | 2次元P-SV計算モジュール 簡便法による減衰       |
| `ch06/fdm_psv1.f90`    | `p.130`    | 2次元P-SV計算コード本体 簡便法による減衰       |
| `ch06/m_psv2.f90`      | `p.162`    | 2次元P-SV計算コード本体 粘弾性体による減衰     |
| `ch06/fdm_psv2.f90`    | `p.162`    | 2次元P-SV計算コード本体 粘弾性体による減衰     |
| | |
| | |
| `ch07/m_psv1.f90`      | `p.179`    | 2次元P-SV計算モジュール 吸収境界条件なし       |
| `ch07/fdm_psv1_P.f90`  | `p.179`    | 2次元P-SV計算コード本体 吸収境界条件なし P震源 |
| `ch07/fdm_psv1_S.f90`  | `p.179`    | 2次元P-SV計算コード本体 吸収境界条件なし S震源 |
| `ch07/m_psv2.f90`      | `p.179`    | 2次元P-SV計算モジュール 一方向波動方程式       |
| `ch07/fdm_psv2_P.f90`  | `p.179`    | 2次元P-SV計算コード本体 一方向波動方程式 P震源 |
| `ch07/fdm_psv2_S.f90`  | `p.179`    | 2次元P-SV計算コード本体 一方向波動方程式 S震源 |
| `ch07/m_psv3.f90`      | `p.184`    | 2次元P-SV計算モジュール Cerjanのスポンジ       |
| `ch07/fdm_psv3_P.f90`  | `p.184`    | 2次元P-SV計算コード本体 Cerjanのスポンジ P震源 |
| `ch07/fdm_psv3_S.f90`  | `p.184`    | 2次元P-SV計算コード本体 Cerjanのスポンジ S震源 |
| `ch07/m_psv4.f90`      | `p.186`    | 2次元P-SV計算モジュール 一方向+Cerjan          |
| `ch07/fdm_psv4_P.f90`  | `p.186`    | 2次元P-SV計算コード本体 一方向+Cerjan P震源    |
| `ch07/fdm_psv4_S.f90`  | `p.186`    | 2次元P-SV計算コード本体 一方向+Cerjan S震源    |
| `ch07/m_psv5.f90`      | `p.202`    | 2次元P-SV計算モジュール Split-PML              |
| `ch07/fdm_psv5_P.f90`  | `p.202`    | 2次元P-SV計算コード本体 Split-PML P震源        |
| `ch07/fdm_psv5_S.f90`  | `p.202`    | 2次元P-SV計算コード本体 Split-PML S震源        |
| | |
| | |
| `ch08/m_psv1.f90`      | `p.228`    | 2次元P-SV計算モジュール 地表境界条件なし       |
| `ch08/fdm_psv1.f90`    | `p.228`    | 2次元P-SV計算コード本体 地表境界条件なし       |
| `ch08/m_psv2.f90`      | `p.228`    | 2次元P-SV計算モジュール 低次精度差分境界条件   |
| `ch08/fdm_psv2.f90`    | `p.228`    | 2次元P-SV計算コード本体 低次精度差分境界条件   |
| `ch08/m_psv3.f90`      | `p.230`    | 2次元P-SV計算モジュール 地表+海底低次精度差分  |
| `ch08/fdm_psv3.f90`    | `p.230`    | 2次元P-SV計算コード本体 地表+海底低次精度差分  |
| | |
| | |
| `ch09/omp_hello.f90`   | `p.240`    | OpenMPサンプルプログラム                       |
| `ch09/m_psv_omp.f90`   | `p.242`    | 2次元P-SV計算モジュール OpenMP並列化版         |
| `ch09/fdm_psv_omp.f90` | `p.242`    | 2次元P-SV計算モジュール OpenMP並列化版         |
| `ch09/mpi_hello.f90`   | `p.249`    | MPIサンプルプログラム                          |
| `ch09/m_psv_mpi.f90`   | `p.251`    | 2次元P-SV計算モジュール MPI並列化版            |
| `ch09/fdm_psv_mpi.f90` | `p.251`    | 2次元P-SV計算モジュール MPI並列化版            |
| | |
| | |
| `ch10/swpc_A/*`        | `p.287`    | OpenSWPC実行パラメタ 構造モデルA               |
| `ch10/swpc_B/*`        | `p.287`    | OpenSWPC実行パラメタ 構造モデルB               |
| | |
| | |
| `ch11/swpc_lhm/*`      | `p.300`    | OpenSWPCパラメタ 1次元水平成層構造             |
| `ch11/swpc_jivsm/*`    | `p.308`    | OpenSWPCパラメタ JIVSM構造                     |
| `ch11/fault_slip.py`   | `p.312`    | 有限断層破壊データ生成スクリプト               |
</div>

--------

**LICENSE**

The MIT License (MIT)

Copyright 2026 Takuto Maeda, Shunsuke Takemura, and Takashi Furumura

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the “Software”), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

