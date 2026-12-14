/*
* picoquic's own Cubic, as it was before this fork changed cubic.c (see picocubic.c).
* Same licence terms as the rest of picoquic.
*/

#ifndef PICOQUIC_PICOCUBIC_H
#define PICOQUIC_PICOCUBIC_H

#include "picoquic.h"

#ifdef __cplusplus
extern "C" {
#endif

extern picoquic_congestion_algorithm_t* picoquic_picocubic_algorithm;

#ifdef __cplusplus
}
#endif
#endif
