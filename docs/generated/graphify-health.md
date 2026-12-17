# Graphify health (generated)

Run `Rscript dev/graphify-health.R --write` after `graphify update .`.
Do not edit by hand.

The code graph is a **limitation of orientation, not proof of correctness**: an empty graph and clean code look the same.

## Structural invariants

These must stay at zero. `dev/graphify-health.R --check` fails if one moves.

| metric | value |
| --- | ---: |
| dangling endpoints | 0 |
| exact duplicate edges | 0 |
| same-endpoint (collapsed) edges | 0 |
| mutual calls (accepted) | 1 |
| import cycles | 0 |
| unexpected self-loops | 0 |
| recursive calls (accepted) | 1 |

## Known, accepted

Not zero, and not gated: the cause is understood.

| metric | value | status |
| --- | ---: | --- |
| self-loops | 1 | accepted: `calls` self-edges are recursive functions; non-call self-loops outside `.tools/` still fail `--check` |

## Community labels

A label that echoes a filename is honest for a single-file community and misleading for a multi-file one. `--check` warns (never fails) when any label is `missing`, `duplicate` or `echo-stale`.

| status | communities |
| --- | ---: |
| `missing` | 460 |
| `duplicate` | 0 |
| `echo-stale` | 11 |
| `echo-honest` | 298 |
| `named` | 100 |

### Actionable

| cid | nodes | files | label |
| ---: | ---: | ---: | --- |
| 723 | 177 | 28 | `` |
| 77 | 165 | 39 | `` |
| 440 | 151 | 30 | `` |
| 0 | 139 | 3 | `` |
| 718 | 138 | 33 | `` |
| 21 | 137 | 1 | `` |
| 51 | 137 | 28 | `` |
| 793 | 126 | 27 | `` |
| 245 | 114 | 24 | `` |
| 16 | 104 | 22 | `` |
| 781 | 101 | 21 | `` |
| 524 | 96 | 45 | `` |
| 4 | 94 | 16 | `` |
| 624 | 92 | 15 | `` |
| 799 | 91 | 24 | `` |
| 10 | 91 | 1 | `` |
| 629 | 90 | 20 | `` |
| 287 | 86 | 14 | `` |
| 828 | 83 | 14 | `` |
| 74 | 77 | 15 | `` |
| 850 | 76 | 1 | `` |
| 407 | 75 | 19 | `` |
| 15 | 74 | 3 | `` |
| 827 | 74 | 14 | `` |
| 31 | 73 | 22 | `` |
| 754 | 73 | 20 | `` |
| 8 | 73 | 66 | `` |
| 81 | 69 | 12 | `` |
| 764 | 67 | 16 | `` |
| 124 | 66 | 12 | `` |
| 258 | 66 | 16 | `` |
| 568 | 66 | 12 | `` |
| 734 | 66 | 15 | `` |
| 61 | 65 | 16 | `` |
| 343 | 64 | 12 | `` |
| 19 | 63 | 8 | `` |
| 83 | 62 | 1 | `` |
| 18 | 61 | 6 | `` |
| 27 | 61 | 1 | `` |
| 341 | 60 | 10 | `` |
| 888 | 58 | 11 | `` |
| 170 | 57 | 12 | `` |
| 104 | 56 | 17 | `` |
| 410 | 56 | 4 | `` |
| 776 | 56 | 16 | `` |
| 297 | 53 | 8 | `` |
| 86 | 53 | 12 | `` |
| 101 | 52 | 3 | `` |
| 375 | 52 | 1 | `` |
| 102 | 51 | 1 | `` |
| 11 | 51 | 12 | `` |
| 762 | 50 | 10 | `` |
| 171 | 49 | 10 | `` |
| 311 | 49 | 8 | `` |
| 543 | 49 | 9 | `` |
| 60 | 49 | 10 | `` |
| 233 | 47 | 2 | `` |
| 28 | 47 | 1 | `` |
| 530 | 47 | 7 | `` |
| 120 | 46 | 2 | `` |
| 128 | 46 | 18 | `` |
| 167 | 46 | 8 | `` |
| 20 | 46 | 14 | `` |
| 3 | 46 | 1 | `` |
| 325 | 46 | 3 | `` |
| 583 | 46 | 9 | `` |
| 295 | 44 | 11 | `` |
| 7 | 44 | 10 | `` |
| 115 | 43 | 1 | `` |
| 25 | 43 | 1 | `` |
| 353 | 42 | 6 | `` |
| 509 | 42 | 8 | `` |
| 78 | 42 | 1 | `` |
| 82 | 41 | 14 | `` |
| 90 | 41 | 9 | `` |
| 157 | 40 | 1 | `` |
| 91 | 40 | 1 | `` |
| 146 | 39 | 11 | `` |
| 6 | 39 | 3 | `` |
| 744 | 39 | 16 | `` |
| 9 | 39 | 6 | `` |
| 30 | 36 | 6 | `` |
| 853 | 36 | 8 | `` |
| 235 | 35 | 7 | `` |
| 248 | 35 | 9 | `` |
| 477 | 35 | 10 | `` |
| 532 | 35 | 8 | `` |
| 65 | 35 | 1 | `` |
| 79 | 35 | 1 | `` |
| 116 | 34 | 7 | `` |
| 491 | 34 | 1 | `` |
| 863 | 34 | 6 | `` |
| 80 | 34 | 6 | `` |
| 778 | 33 | 12 | `` |
| 85 | 33 | 1 | `` |
| 122 | 32 | 1 | `` |
| 144 | 31 | 1 | `` |
| 178 | 31 | 1 | `` |
| 285 | 31 | 6 | `` |
| 93 | 31 | 1 | `` |
| 87 | 31 | 1 | `` |
| 161 | 30 | 1 | `` |
| 881 | 30 | 8 | `` |
| 111 | 29 | 1 | `` |
| 112 | 29 | 1 | `` |
| 145 | 29 | 1 | `` |
| 158 | 29 | 5 | `` |
| 338 | 29 | 5 | `` |
| 97 | 29 | 1 | `` |
| 138 | 28 | 1 | `` |
| 162 | 28 | 1 | `` |
| 205 | 28 | 2 | `` |
| 214 | 28 | 3 | `` |
| 272 | 28 | 1 | `` |
| 274 | 28 | 6 | `` |
| 339 | 28 | 8 | `` |
| 616 | 28 | 1 | `` |
| 147 | 28 | 1 | `` |
| 17 | 27 | 6 | `` |
| 151 | 26 | 1 | `` |
| 177 | 26 | 1 | `` |
| 185 | 26 | 1 | `` |
| 192 | 26 | 3 | `` |
| 284 | 26 | 5 | `` |
| 337 | 26 | 2 | `` |
| 349 | 26 | 6 | `` |
| 476 | 26 | 6 | `` |
| 14 | 26 | 1 | `` |
| 22 | 25 | 8 | `` |
| 557 | 25 | 2 | `` |
| 215 | 24 | 1 | `` |
| 226 | 24 | 1 | `` |
| 257 | 24 | 1 | `` |
| 286 | 24 | 8 | `` |
| 370 | 24 | 2 | `` |
| 43 | 24 | 3 | `` |
| 454 | 24 | 1 | `` |
| 199 | 23 | 1 | `` |
| 276 | 23 | 1 | `` |
| 280 | 23 | 5 | `` |
| 321 | 23 | 1 | `` |
| 469 | 23 | 1 | `` |
| 270 | 23 | 17 | `` |
| 342 | 23 | 4 | `` |
| 134 | 22 | 3 | `` |
| 195 | 22 | 1 | `` |
| 234 | 22 | 4 | `` |
| 288 | 22 | 3 | `` |
| 46 | 22 | 1 | `` |
| 92 | 22 | 2 | `` |
| 550 | 22 | 6 | `` |
| 126 | 21 | 1 | `` |
| 281 | 21 | 6 | `` |
| 348 | 21 | 2 | `` |
| 376 | 21 | 1 | `` |
| 397 | 21 | 1 | `` |
| 416 | 21 | 1 | `` |
| 466 | 21 | 4 | `` |
| 518 | 21 | 2 | `` |
| 255 | 20 | 1 | `` |
| 29 | 20 | 5 | `` |
| 34 | 20 | 4 | `` |
| 350 | 20 | 5 | `` |
| 362 | 20 | 6 | `` |
| 658 | 20 | 1 | `` |
| 861 | 20 | 3 | `` |
| 256 | 20 | 6 | `` |
| 453 | 20 | 1 | `` |
| 455 | 20 | 1 | `` |
| 458 | 20 | 1 | `` |
| 108 | 19 | 2 | `` |
| 163 | 19 | 1 | `` |
| 23 | 19 | 1 | `` |
| 369 | 19 | 3 | `` |
| 371 | 19 | 5 | `` |
| 461 | 19 | 1 | `` |
| 765 | 19 | 5 | `` |
| 789 | 19 | 2 | `` |
| 1 | 18 | 3 | `` |
| 12 | 18 | 1 | `` |
| 139 | 18 | 1 | `` |
| 35 | 18 | 1 | `` |
| 37 | 18 | 1 | `` |
| 493 | 18 | 1 | `` |
| 517 | 18 | 1 | `` |
| 544 | 18 | 1 | `` |
| 615 | 18 | 2 | `` |
| 546 | 18 | 1 | `` |
| 558 | 18 | 1 | `` |
| 581 | 18 | 1 | `` |
| 219 | 17 | 1 | `` |
| 247 | 17 | 1 | `` |
| 271 | 17 | 1 | `` |
| 319 | 17 | 1 | `` |
| 395 | 17 | 5 | `` |
| 409 | 17 | 1 | `` |
| 504 | 17 | 6 | `` |
| 560 | 17 | 1 | `` |
| 591 | 17 | 1 | `` |
| 283 | 17 | 1 | `` |
| 394 | 16 | 3 | `` |
| 406 | 16 | 3 | `` |
| 498 | 16 | 1 | `` |
| 194 | 15 | 1 | `` |
| 326 | 15 | 1 | `` |
| 438 | 15 | 1 | `` |
| 441 | 15 | 1 | `` |
| 442 | 15 | 2 | `` |
| 623 | 15 | 1 | `` |
| 388 | 15 | 1 | `` |
| 378 | 14 | 3 | `` |
| 414 | 14 | 5 | `` |
| 423 | 14 | 2 | `` |
| 511 | 14 | 3 | `` |
| 555 | 14 | 2 | `` |
| 641 | 14 | 3 | `` |
| 871 | 14 | 4 | `` |
| 96 | 14 | 1 | `` |
| 26 | 14 | 1 | `` |
| 393 | 14 | 1 | `` |
| 412 | 14 | 1 | `` |
| 448 | 14 | 1 | `` |
| 714 | 14 | 1 | `` |
| 127 | 13 | 1 | `` |
| 298 | 13 | 5 | `` |
| 373 | 13 | 1 | `` |
| 425 | 13 | 1 | `` |
| 494 | 13 | 1 | `` |
| 445 | 13 | 1 | `` |
| 456 | 13 | 1 | `` |
| 470 | 13 | 1 | `` |
| 184 | 12 | 1 | `` |
| 232 | 12 | 1 | `` |
| 426 | 12 | 2 | `` |
| 430 | 12 | 1 | `` |
| 446 | 12 | 1 | `` |
| 459 | 12 | 5 | `` |
| 479 | 12 | 3 | `` |
| 484 | 12 | 6 | `` |
| 497 | 12 | 3 | `` |
| 514 | 12 | 2 | `` |
| 535 | 12 | 1 | `` |
| 59 | 12 | 1 | `` |
| 463 | 12 | 1 | `` |
| 474 | 12 | 12 | `` |
| 574 | 12 | 1 | `` |
| 695 | 12 | 1 | `` |
| 726 | 12 | 1 | `` |
| 98 | 12 | 1 | `` |
| 437 | 11 | 1 | `` |
| 500 | 11 | 1 | `` |
| 508 | 11 | 1 | `` |
| 521 | 11 | 1 | `` |
| 537 | 11 | 3 | `` |
| 563 | 11 | 4 | `` |
| 589 | 11 | 1 | `` |
| 613 | 11 | 1 | `` |
| 701 | 11 | 1 | `` |
| 745 | 11 | 1 | `` |
| 884 | 11 | 4 | `` |
| 193 | 11 | 1 | `` |
| 246 | 11 | 1 | `` |
| 260 | 11 | 1 | `` |
| 481 | 11 | 1 | `` |
| 522 | 11 | 1 | `` |
| 564 | 11 | 1 | `` |
| 728 | 11 | 1 | `` |
| 740 | 11 | 1 | `` |
| 588 | 10 | 1 | `` |
| 590 | 10 | 2 | `` |
| 617 | 10 | 3 | `` |
| 699 | 10 | 1 | `` |
| 721 | 10 | 1 | `` |
| 432 | 10 | 1 | `` |
| 575 | 10 | 1 | `` |
| 576 | 10 | 1 | `` |
| 712 | 10 | 1 | `` |
| 750 | 10 | 1 | `` |
| 768 | 10 | 1 | `` |
| 779 | 10 | 2 | `` |
| 855 | 10 | 1 | `` |
| 383 | 9 | 3 | `` |
| 428 | 9 | 1 | `` |
| 538 | 9 | 1 | `` |
| 592 | 9 | 1 | `` |
| 611 | 9 | 1 | `` |
| 700 | 9 | 4 | `` |
| 722 | 9 | 1 | `` |
| 725 | 9 | 1 | `` |
| 741 | 9 | 1 | `` |
| 752 | 9 | 1 | `` |
| 770 | 9 | 1 | `` |
| 775 | 9 | 1 | `` |
| 315 | 9 | 1 | `` |
| 340 | 9 | 1 | `` |
| 439 | 9 | 1 | `` |
| 536 | 9 | 1 | `` |
| 571 | 9 | 1 | `` |
| 573 | 9 | 1 | `` |
| 692 | 9 | 1 | `` |
| 710 | 9 | 1 | `` |
| 715 | 9 | 1 | `` |
| 732 | 9 | 1 | `` |
| 735 | 9 | 1 | `` |
| 813 | 9 | 1 | `` |
| 693 | 8 | 1 | `` |
| 706 | 8 | 1 | `` |
| 720 | 8 | 3 | `` |
| 738 | 8 | 1 | `` |
| 739 | 8 | 1 | `` |
| 742 | 8 | 1 | `` |
| 757 | 8 | 1 | `` |
| 760 | 8 | 2 | `` |
| 795 | 8 | 1 | `` |
| 798 | 8 | 1 | `` |
| 435 | 8 | 1 | `` |
| 485 | 8 | 1 | `` |
| 490 | 8 | 1 | `` |
| 507 | 8 | 1 | `` |
| 510 | 8 | 1 | `` |
| 556 | 8 | 1 | `` |
| 614 | 8 | 1 | `` |
| 652 | 8 | 1 | `` |
| 708 | 8 | 1 | `` |
| 709 | 8 | 1 | `` |
| 716 | 8 | 1 | `` |
| 717 | 8 | 1 | `` |
| 724 | 8 | 1 | `` |
| 730 | 8 | 1 | `` |
| 766 | 8 | 1 | `` |
| 777 | 8 | 1 | `` |
| 782 | 8 | 1 | `` |
| 787 | 8 | 1 | `` |
| 801 | 8 | 1 | `` |
| 841 | 8 | 1 | `` |
| 731 | 7 | 2 | `` |
| 759 | 7 | 1 | `` |
| 761 | 7 | 1 | `` |
| 763 | 7 | 1 | `` |
| 767 | 7 | 1 | `` |
| 847 | 7 | 1 | `` |
| 38 | 7 | 1 | `` |
| 457 | 7 | 1 | `` |
| 534 | 7 | 1 | `` |
| 580 | 7 | 1 | `` |
| 603 | 7 | 1 | `` |
| 621 | 7 | 1 | `` |
| 697 | 7 | 1 | `` |
| 703 | 7 | 1 | `` |
| 704 | 7 | 1 | `` |
| 707 | 7 | 1 | `` |
| 729 | 7 | 1 | `` |
| 749 | 7 | 1 | `` |
| 751 | 7 | 1 | `` |
| 753 | 7 | 1 | `` |
| 756 | 7 | 1 | `` |
| 802 | 7 | 1 | `` |
| 808 | 7 | 1 | `` |
| 815 | 7 | 1 | `` |
| 817 | 7 | 1 | `` |
| 819 | 7 | 1 | `` |
| 820 | 7 | 1 | `` |
| 829 | 7 | 1 | `` |
| 844 | 7 | 1 | `` |
| 846 | 7 | 1 | `` |
| 480 | 6 | 1 | `` |
| 748 | 6 | 1 | `` |
| 773 | 6 | 1 | `` |
| 797 | 6 | 2 | `` |
| 577 | 6 | 1 | `` |
| 600 | 6 | 1 | `` |
| 702 | 6 | 1 | `` |
| 713 | 6 | 1 | `` |
| 769 | 6 | 1 | `` |
| 784 | 6 | 1 | `` |
| 785 | 6 | 1 | `` |
| 788 | 6 | 1 | `` |
| 791 | 6 | 1 | `` |
| 792 | 6 | 1 | `` |
| 812 | 6 | 1 | `` |
| 821 | 6 | 1 | `` |
| 842 | 6 | 1 | `` |
| 845 | 6 | 1 | `` |
| 857 | 6 | 1 | `` |
| 867 | 6 | 1 | `` |
| 873 | 6 | 1 | `` |
| 772 | 5 | 1 | `` |
| 859 | 5 | 3 | `` |
| 559 | 5 | 1 | `` |
| 570 | 5 | 1 | `` |
| 578 | 5 | 1 | `` |
| 579 | 5 | 1 | `` |
| 585 | 5 | 1 | `` |
| 626 | 5 | 1 | `` |
| 628 | 5 | 1 | `` |
| 630 | 5 | 1 | `` |
| 634 | 5 | 1 | `` |
| 644 | 5 | 1 | `` |
| 645 | 5 | 1 | `` |
| 694 | 5 | 1 | `` |
| 696 | 5 | 1 | `` |
| 698 | 5 | 1 | `` |
| 727 | 5 | 1 | `` |
| 736 | 5 | 1 | `` |
| 746 | 5 | 1 | `` |
| 747 | 5 | 1 | `` |
| 771 | 5 | 1 | `` |
| 774 | 5 | 1 | `` |
| 794 | 5 | 1 | `` |
| 816 | 5 | 1 | `` |
| 823 | 5 | 1 | `` |
| 824 | 5 | 1 | `` |
| 825 | 5 | 1 | `` |
| 826 | 5 | 1 | `` |
| 862 | 5 | 1 | `` |
| 870 | 5 | 1 | `` |
| 872 | 5 | 1 | `` |
| 874 | 5 | 1 | `` |
| 719 | 4 | 1 | `` |
| 733 | 4 | 1 | `` |
| 737 | 4 | 2 | `` |
| 876 | 4 | 2 | `` |
| 705 | 4 | 1 | `` |
| 786 | 4 | 1 | `` |
| 804 | 4 | 1 | `` |
| 805 | 4 | 1 | `` |
| 806 | 4 | 1 | `` |
| 830 | 4 | 1 | `` |
| 831 | 4 | 1 | `` |
| 832 | 4 | 1 | `` |
| 833 | 4 | 1 | `` |
| 834 | 4 | 1 | `` |
| 835 | 4 | 1 | `` |
| 836 | 4 | 1 | `` |
| 837 | 4 | 1 | `` |
| 838 | 4 | 1 | `` |
| 839 | 4 | 1 | `` |
| 840 | 4 | 1 | `` |
| 852 | 4 | 1 | `` |
| 856 | 4 | 1 | `` |
| 879 | 4 | 1 | `` |
| 885 | 4 | 1 | `` |
| 886 | 4 | 1 | `` |
| 887 | 4 | 1 | `` |
| 780 | 3 | 2 | `` |
| 783 | 3 | 1 | `` |
| 860 | 3 | 1 | `` |
| 790 | 3 | 1 | `` |
| 796 | 3 | 1 | `` |
| 849 | 3 | 1 | `` |
| 533 | 2 | 1 | `` |
| 743 | 2 | 1 | `` |
| 755 | 2 | 1 | `` |
| 758 | 2 | 1 | `` |
| 800 | 2 | 1 | `` |
| 810 | 2 | 1 | `` |
| 818 | 2 | 1 | `` |
| 891 | 2 | 1 | `` |
| 711 | 2 | 1 | `` |
| 848 | 1 | 0 | `` |
| 42 | 158 | 157 | `INDEX.md` |
| 132 | 40 | 2 | `prose-tics.R` |
| 156 | 35 | 4 | `check-case.R` |
| 191 | 30 | 3 | `check-handrolled.R` |
| 231 | 26 | 3 | `check-empty-schema.R` |
| 213 | 25 | 3 | `check-casts.R` |
| 243 | 25 | 9 | `check-unused.R` |
| 259 | 25 | 5 | `helper-criterion-fixtures.R` |
| 269 | 23 | 3 | `check-missing.R` |
| 41 | 23 | 3 | `run_kasp.R` |
| 333 | 21 | 2 | `crisprbase_registry.R` |

### Relabel provenance

No relabel pass recorded (`.graphify_labels.origin.json` absent).

## Size

| metric | value |
| --- | ---: |
| nodes | 18 961 |
| edges | 32 256 |
| communities | 869 |
| nodes without `source_file` | 484 |

## Nodes without a `source_file`

Most are expected. `external_function` is the AST record of a call into
another package: it has no file here, and `explain` on one shows its
callers, not its definition. `package_function` is published deliberately by
`dev/graphify-handrolled.R` for a hand-roll's replacement; when the same
`pkg::fn` already exists as an AST node the injection reuses that node, so
`explain "pkg::fn"` resolves to one node and shows the `supersedes` edge.
Two kinds are accidental and unexplained by the extractor: the 13 `concept`
nodes are `import`/`source()` targets -- Python modules (`argparse`, `json`,
`urllib_request`) and R `source()` paths rendered as absolute ids
(`root_development_..._xlsx_read_r`) -- with a raw id for a label and no
file, and `external_class` has the same shape.
`explain` on any of them is vague by construction -- there is no definition
to show. The external-symbol total is a drift signal; the concept total should
be zero, and is not.

| kind | count |
| --- | ---: |
| external_function | 393 |
| package | 60 |
| concept | 27 |
| package_function | 3 |
| external_class | 1 |

## Granularity and interfaces

Graphify's R extractor emits a node per function (a nested closure included), per file, and per assignment, top-level or local. The split is where the noise is: 175 nested function nodes under `R/` (closures, a helper defined inside another function) and 0 nested assignment(s) -- against 4 358 inside `tests/` -- `test_that()` and `local()` bodies mint a node per local -- and 267 in `data-raw/`. Most such nodes are leaves reachable only through their file's `contains` edge; a leaf adds no seam, so the leaf ratio -- not the raw node count -- is the entity-multiplication signal.

| metric | value |
| --- | ---: |
| nodes: `function` | 3 452 |
| nodes: `variable` | 9 788 |
| nodes: `file` | 650 |
| degree-1 (leaf) nodes | 12 466 (66%) |
| …of which `variable` | 9 777 |
| nested (indented) nodes | 5 749 (31% of located) |
| labels shared by >1 node | 1 301 (8 761 nodes) |
| nodes under `R/` | 2 279 (12%) |
| nodes under `data-raw/`, `tests/`, `dev/` | 11 402 (60%) |
| exported functions with a node | 170 / 170 |
| S3 methods with a node | 55 / 56 |
| generics with a node | 7 / 15 |
| `generic`/`method` pairs joined by an edge | 1 |

Every export (175/175) and all but one S3 method have a node. The absent method is `+.marker_plan()`: it is defined as `"+.marker_plan" <- function`, and graphify's `binding()` accepts only an identifier left-hand side, so a string-named assignment is dropped. The 7 generics without a node are external (`+`, `plot`, `print` and four `vctrs::`): the package implements their methods but does not define the generic, so no package node exists. That is honest, not a gap. graphify's R extractor emits no `generic -> method` relation and no exported/internal flag (`interface_dispatch.py` covers C#, Java, Swift and other languages, not R), so the single pair counted above is a plain `calls` edge (`marker_primers.marker_lax()` calls `marker_primers()` in its body), not dispatch. "What implements `marker_chunk()`" is a label-prefix query, not a traversal. The duplicate labels are not duplicate entities: two `ext()` nodes are two files' helpers, but `explain ext` is ambiguous because R has no namespaces.

### Function / variable nodes: top-level vs nested

| kind | top-level | nested |
| --- | ---: | ---: |
| `function` | 3 053 | 399 |
| `variable` | 4 667 | 5 121 |

### Nested nodes by directory

| dir | nested nodes |
| --- | ---: |
| `tests/` | 4 358 |
| `data-raw/` | 267 |
| `dev/` | 615 |
| `inst/` | 12 |
| `R/` | 175 |

### `R/` files by size

Largest files first; `functions` is the `function` node count for the file.

| file | functions | lines |
| --- | ---: | ---: |
| `R/marker_plots_map.R` | 20 | 1 200 |
| `R/marker_plots.R` | 39 | 1 191 |
| `R/marker_assemble_kasp.R` | 11 | 1 180 |
| `R/marker_thermo.R` | 38 | 1 149 |
| `R/marker_artefact.R` | 37 | 1 144 |
| `R/marker_core.R` | 29 | 1 141 |
| `R/marker_plan.R` | 31 | 1 120 |
| `R/marker_specificity.R` | 23 | 1 119 |
| `R/marker_plot_methods.R` | 34 | 1 077 |

## Code ↔ documentation

The graph cannot see `man/`, so this reads the source: for each export it compares roxygen `@param` names with `formals()`, resolving `@rdname` topics (one Rd block documents several aliases). It is a distance, not a faithfulness check: whether the prose describes the body needs a model, and that layer is not built.

| metric | value |
| --- | ---: |
| exports checked | 170 |
| exports without a roxygen block | 0 |
| undocumented parameters | 0 |
| documented-but-absent parameters | 0 |
| missing `@return` | 0 |
| missing `@examples` | 6 |

Undocumented and phantom parameters are gated by `--check`. Missing `@return`: none.

## Semantic extraction (local LLM)

`dev/graphify-semantic.sh` is the only step that calls a model. Its output is cached under `graphify-out/cache/semantic/` and keyed by `semantic_hash` in the manifest, so an unchanged file is not re-asked. A graph built by `graphify update .` is AST-only: provenance tags every node and edge it writes `_origin: ast`, and the AST pass itself emits INFERRED `references` edges. So the INFERRED total below is **not** evidence the model ran, and a `concept` label does not prove semantic origin either. Count the pass by `_origin == "semantic"`; `nodes from the model` below is that count and is the only number here that the LLM pass moves. `concept` is a trap: graphify's AST pass mints `concept` nodes for Python `import` and R `source()` targets, so a nonzero `concept` count is an extractor artifact, not model output. For this corpus the LLM pass is not the first lever anyway: the R docs are structured (roxygen, `man/*.Rd`, vignette headings and code chunks), so deterministic stubs and the `@param` check above yield doc-to-code facts with no model.

| metric | value |
| --- | ---: |
| document-like files | 476 |
| with a `semantic_hash` | 0 |
| nodes from the model | 0 |
| concept nodes (any origin) | 27 |
| …of which import/source targets (no `source_file`) | 27 |
| INFERRED edges | 6 521 |
| …from the AST pass | 6 521 |
| …from the model | 0 |

## God nodes

Defined here as the top targets by **in-degree over `calls`**: how often the
rest of the code calls this. (Graphify's own ranking mixes document nodes and
is not reproduced.)

Read this as the **third-party plumbing this package leans on**, not as the package's own interfaces. The R resolver resolves `pkg::fn()` calls to an `external_function` node but a bare internal call only inside one file, so this table is in-degree from one file at a time, and the internal helpers below (which `dev/graphify-calls.R` links across files) are under-counted here. A function called only from tests, `@examples` or a demo is not a seam at all: `ath_genome()` has 0 `R/` callers and is a TAIR10 demo fixture, not an interface.

| node | callers |
| --- | ---: |
| `tibble::tibble()` | 437 |
| `abort_msg()` | 357 |
| `dplyr::bind_rows()` | 106 |
| `stats::setNames()` | 85 |
| `Biostrings::DNAStringSet()` | 77 |
| `fs::path()` | 76 |
| `Biostrings::DNAString()` | 71 |
| `fs::file_exists()` | 65 |
| `glue::glue()` | 62 |
| `Biostrings::reverseComplement()` | 60 |

### Internal seams

The package's own interfaces, measured: distinct files under `R/` that call each function, from the cross-file pass. Broad and shallow is the house style (many small helpers, no hub), so the list is long-tailed rather than headed by one god node.

| function | calling files |
| --- | ---: |
| `abort_msg()()` | 89 |
| `bad_position()()` | 28 |
| `need_cols()()` | 27 |
| `check_scan_radius()()` | 17 |
| `marker_design_checks()()` | 17 |
| `snp_template()()` | 17 |
| `warn_msg()()` | 17 |
| `marker_scheme()()` | 15 |
| `refuse_links()()` | 15 |
| `check_window()()` | 14 |
| `genome_seq()()` | 14 |
| `declared_path()()` | 13 |

## Known gaps

Adopted from GWASILIY's graph practice.

| gap | status | note |
| --- | --- | --- |
| hand-roll ledger | data | `dev/handrolled.yml` holds the decisions; `dev/check-handrolled.R` reads it |
| `supersedes` graph edges | adopted | `dev/graphify-handrolled.R` injects one `supersedes` edge per entry, reusing the AST `pkg::fn()` node when it exists and creating a `package::function` node otherwise; idempotent, and `dev/check.R` runs it |
| default label prompt on rebuild | guarded | `graphify update .` re-runs the weak built-in prompt on changed communities; the strict pass and the origin ledger record and repair it |
| `dev/relabel-bonsai.R` helper | shipped | repeatable strict pass; defaults to missing/duplicate/echo-stale, `--all-echo` also renames the honest single-file echoes, `--cids=` repairs one name, and a proposal equal to the current label is kept, not counted as a rename. A rebuild that renumbers communities drops label keys; the pass restores them as `missing` and names them |
| vignettes/ and man/ coverage | partial | `.graphifyrc` maps `.Rmd` to markdown, so `vignettes/*.Rmd` **are** indexed (91 `document` nodes). `man/*.Rd` is not, and `.graphifyrc` leaves it unmapped on purpose: mapping it measures as a net loss (189 `document` nodes but communities 432 -> 600, 218 singletons, every curated label renumbered). Read `man/*.Rd` as text for doc<->code faithfulness instead |
| single-file echo labels (254) | skipped | a file-echo name is honest for a one-file community; the strict pass renames only missing/duplicate/echo-stale, `--all-echo` opts in |
| nested-local assignment leaves | accepted | `variable` nodes include function locals: `test_that()`/`local()` bodies in `tests/` mint 4 229 nested nodes ( 5 749 nested nodes in all), and most are leaves with only their file's `contains` edge. They hold no seam; graphify has no per-kind knob, so the only lever is a `.graphifyignore` path exclusion, which also drops the `tests/` map |
| R S3 dispatch edges | gap | every export and 91/92 S3 methods have nodes (`+.marker_plan()` is dropped: a string-named LHS fails graphify's identifier-only `binding()`); the 7 generics without nodes are external implementations. No `generic -> method` relation and no exported/internal flag (`interface_dispatch.py` covers C#, Java, Swift and others, not R), so "what implements `marker_chunk()`" is a label-prefix query |
| code ↔ documentation faithfulness | partial | `dev/graphify-health.R` compares each export's `@param` names with `formals()` and gates undocumented or phantom parameters; whether the prose describes the body is not checked -- that needs the local model, and it is not built |
| cross-file call resolution | shipped | The R resolver binds a bare call only inside the caller's own file, and resolves a cross-file call only through an `imports_from` edge, which it creates from an explicit `source()` call. An R package has neither: it declares dependencies in `NAMESPACE`/`Collate`, not with `source()`, so the AST alone left **0 cross-file** `calls` edges and every community a file island. `dev/graphify-calls.R` closes it with  2 080 INFERRED edges keyed on a package-wide unique function name (ambiguous names, shadowed locals and test fixtures are skipped, never guessed). Run it after every rebuild: a rebuild is AST-only and drops the pass. |
| semantic layer in graph.json | drift | `graphify update .` writes an AST-only graph (`_origin: ast` on every node and edge); the semantic cache under `graphify-out/cache/semantic/` holds chunk results that are **not** merged into `graph.json`, so a current graph has 0 `_origin: semantic` nodes and 0 `semantic_hash` in the manifest until `dev/graphify-semantic.sh` runs to completion. Re-running it is a decision, not maintenance: the pass does not finish a document at bonsai's 31 tok/s (see the lever table), so budget hours and expect `finish=length` |
| curated label → graph.json | adopted | `dev/relabel-bonsai.R` writes `graphify-out/.graphify_labels.json` and then propagates every name into the `community_name` cached on each node in `graph.json`, so `explain`/`query`/`path` agree with the health table. Propagation runs even when nothing was relabelled, so a rebuild without a rename still picks up names curated in an earlier pass |

## Configuration levers

What is wired into graphify here, and what is deliberately not. `open` is usable in the installed build but not adopted; `skipped` has no consumer; `rejected` was tried and measured to lose more than it gains.

| lever | status | note |
| --- | --- | --- |
| `graphify update .` | shipped | code-only re-extract, no LLM; first step of Rerun below |
| strict label pass + origin ledger | shipped | `dev/relabel-bonsai.R`; all communities named, every pass recorded |
| `supersedes` edges from the hand-roll ledger | shipped | see Known gaps; answers "what replaced this hand-roll" |
| local LLM semantic backend | shipped | `extract --backend=openai` via `dev/graphify-semantic.sh`; reads `OPENAI_BASE_URL`/`OPENAI_MODEL` (bonsai), 2 slots, `--token-budget 12000`. Measured on this box: it never finishes a document. One 18.6 KB doc took 692 s, 6449 prompt tokens and 16000 output tokens, `finish=length`, unfinished; the head is valid JSON but the node ids degenerate (`..._final_final`), and output grows with document length at 31 tok/s, so `ROADMAP.md` would need ~46 min of generation per cycle. The thinking knob is exonerated: a 76-token probe answers clean JSON in 5.5 s with and without it. No per-file semantic skip and no output cap exist (`--token-budget` is prompt-side, `GRAPHIFY_MAX_OUTPUT_TOKENS` a global ceiling). So: routine rebuilds use `graphify update .` (code-only); the semantic pass is a deliberate, rare event, not a step. Coverage and yield in 'Semantic extraction' |
| `dev/graphify-faithfulness.R` (per-export doc<->code) | shipped | one call per export, prose against body, verdict `match`/`partial`/ `contradicts`; 173 exports, median 5.6 s, 103/69/1 on the run of 2026-11-16. Small contexts are the reason this finishes where the document pass cannot: a roxygen block plus 70 body lines stays under ~1.5 k prompt tokens at 31 tok/s. `@rdname` aliases are skipped (their prose belongs to the topic owner) and the prompt forbids `contradicts` when the body delegates or is marked elided: without those two rules 6 of 7 `contradicts` were artefacts. Writes gitignored `graphify-out/faithfulness.md`; not in `dev/check.R` (needs the model) |
| `diagnose multigraph` | shipped | `graphify diagnose multigraph --json` independently confirms 0 dangling, 0 duplicate and 0 collapsed edges, and lists the missing-`source_file` warnings (the external nodes in the table above); it does not replace `--check`, which gates the same invariants plus cycles and labels |
| `export callflow-html` | open | Mermaid architecture/call-flow HTML from the same graph; a candidate for the architecture doc, but no reader is wired to it yet |
| `GRAPHIFY_QUERY_LOG` | open | opt-in log of agent `query`/`explain` calls; would show which nodes agents actually ask for, so the graph can be tuned to real questions. Off by default; enable when there is a reason to read the log |
| `export wiki` | shipped | 411 articles in gitignored `graphify-out/wiki/`, one per community plus an index; template-only, no LLM, so its quality is the curated labels |
| git hook (`graphify hook install`) | shipped | post-commit/checkout/merge/rewrite plus the graph merge driver; it runs `update` only (no LLM), so `dev/graphify-health.R --write` stays manual |
| `.graphifyignore` | shipped | `data-raw/proposed/`, `results/`, `.tmp/`, `.tools/` are design scratch or vendored tooling, not package API; a rebuild prunes them, and the file can only ever add exclusions |
| per-kind node pruning | skipped | no CLI or rc knob drops `variable` leaves; only a `.graphifyignore` path exclusion can, at the cost of the `tests/`/`data-raw/`/`dev/` map |
| `--mode deep` | skipped | richer INFERRED edges, but a full re-extract and it re-names changed communities with the weak built-in prompt; no consumer here |
| `dev/graphify-calls.R` | shipped | the AST pass resolves `calls` only inside one file, so every community was a file island; this deterministic post-pass re-reads `R/` with srcref attribution and adds  2 080  cross-file edges ( 2 080  carry `_origin = calls-pass`) |
| `language.rd=markdown` (man/ in the graph) | rejected | adds 189 `document` nodes, but takes communities 432 -> 600 with 218 singletons (one island per man page) and renumbers every curated label. A gitignored `.md` mirror cannot work either: graphify honours .gitignore, so the stubs never enter the graph. Doc<->code faithfulness reads `man/*.Rd` as text instead |
| `graphify-mcp` | shipped | 0.9.92 does ship an MCP server (`graphify-mcp`, module `graphify.serve`): stdio or Streamable HTTP over the same `graph.json`, with `--graph`, `--port` and `--stateless`. Verified by `graphify-mcp --help`; register it in the editor's `context_servers` to query the graph without a shell-out |
| `query` / `path` / `explain` / `affected` | shipped | verified from the shell: `explain "Biostrings::complement"` resolves one node and shows its `supersedes` edge, `affected "normalise_allele()"` lists its caller; the same four are reachable over MCP (see the row above) |
| `export neo4j` / `graphml` / `obsidian` / `svg` | skipped | no consumer in this repository |

## Provenance

Built at commit `030936204262fa07b19a22c7e44178265455339c`.
The graph matches `HEAD`.

## Rerun

```sh
graphify update .
Rscript dev/graphify-handrolled.R
Rscript dev/graphify-health.R --write
graphify export wiki
graphify export html
# when a label warns: Rscript dev/relabel-bonsai.R [--all-echo]
# one wrong name: Rscript dev/relabel-bonsai.R --cids=N
# semantic pass (opt-in, local LLM): dev/graphify-semantic.sh
# refresh the analysis sidecar: graphify cluster-only . --no-label
```

Do not pass `--no-cluster` to `update`: it drops the community
assignment and duplicates some edges, so the health numbers above
mislead. `cluster-only` is deterministic on an unchanged graph but can
renumber after a rebuild, so re-check the labels and rerun
`dev/relabel-bonsai.R` if it warns.
