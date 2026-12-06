#include "shm.h"
#include <stdio.h>
#include <stdint.h>
#include <string.h>
extern TIM_HandleTypeDef htim2;
extern UART_HandleTypeDef huart2;
#define CHANNELS 2 /* Set to 2 only after connecting second HX711 and configuring PA4 input. */
#define TARE_N 50
static const uint16_t pins[] = {GPIO_PIN_0, GPIO_PIN_1};
static int32_t raw[CHANNELS], baseline[CHANNELS];
static int64_t sum[CHANNELS];
static unsigned count[CHANNELS];
static uint32_t frame;
static void delayus(unsigned n) {
    __HAL_TIM_SET_COUNTER(&htim2,0);
    while (__HAL_TIM_GET_COUNTER(&htim2)<n) {}
}
static void send(const char *s) {
    HAL_UART_Transmit(&huart2,(uint8_t *)s,strlen(s),100);
}
static int acquire(void) {
    uint32_t start=HAL_GetTick();
    uint32_t mask=0;
    for(unsigned i=0;i<CHANNELS;i++) mask|=pins[i];
    while(GPIOA->IDR & mask) {

        if(HAL_GetTick()-start >= 250) {

            char debug[100];

            snprintf(debug, sizeof(debug),
                     "# DEBUG: PA0=%d PA1=%d PA4=%d\r\n",
                     HAL_GPIO_ReadPin(GPIOA, GPIO_PIN_0),
                     HAL_GPIO_ReadPin(GPIOA, GPIO_PIN_1),
                     HAL_GPIO_ReadPin(GPIOA, GPIO_PIN_4));

            send(debug);

            return 0;
        }
    }
    uint32_t data[CHANNELS]={0};
    uint32_t irq=__get_PRIMASK();
    __disable_irq();
    delayus(2);
    for(unsigned b=0;b<25;b++) {
        HAL_GPIO_WritePin(GPIOA,GPIO_PIN_4,GPIO_PIN_SET);
        delayus(2);
        uint32_t bits=GPIOA->IDR;
        if(b<24) for(unsigned i=0;i<CHANNELS;i++) data[i]=(data[i]<<1)|((bits & pins[i])!=0);
        HAL_GPIO_WritePin(GPIOA,GPIO_PIN_4,GPIO_PIN_RESET);
        delayus(2);
    }
    __set_PRIMASK(irq);
    for(unsigned i=0;i<CHANNELS;i++) raw[i]=(data[i]&0x800000u)?(int32_t)data[i]-16777216:(int32_t)data[i];
    return 1;
}
void SHM_Init(void) {
    HAL_TIM_Base_Start(&htim2);
    HAL_GPIO_WritePin(GPIOA,GPIO_PIN_4,GPIO_PIN_RESET);
    HAL_Delay(1000);
    send("# Remove load: automatic tare begins\r\n");
}
void SHM_Step(void) {
    int ready=acquire();
    uint32_t t=HAL_GetTick();
    ++frame;
    for(unsigned i=0;i<CHANNELS;i++) {
        const char *status="OK";
        int32_t corrected=0;
        if(!ready) status="TIMEOUT";
        else if(raw[i]==-8388608 || raw[i]==8388607) status="SAT";
        else if(count[i]<TARE_N) {
            sum[i]+=raw[i];
            if(++count[i]==TARE_N) baseline[i]=(int32_t)(sum[i]/TARE_N);
            status="TARE";
        } else corrected=raw[i]-baseline[i];
        char line[100];
        snprintf(line,sizeof line,"D,%lu,%lu,%u,%ld,%ld,%ld,%s\r\n",(unsigned long)frame,(unsigned long)t,i+1,(long)(ready?raw[i]:0),(long)baseline[i],(long)corrected,status);
        send(line);
    }
}
