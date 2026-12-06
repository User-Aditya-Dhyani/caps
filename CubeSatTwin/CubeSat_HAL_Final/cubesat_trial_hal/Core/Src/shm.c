#include "shm.h"
#include <stdio.h>
#include <stdint.h>
#include <string.h>
extern TIM_HandleTypeDef htim2;
extern UART_HandleTypeDef huart2;
#define CHANNELS 14
#define TARE_N 50
#define WAIT_MS 1000u
#define SCK_PORT GPIOA
#define SCK_PIN GPIO_PIN_0
/* Set GPIO_PULLUP only after verifying DOUT <= VDD+0.3 V.
 * With 5 V logic, internal pulls must be OFF. Floating wires cannot be
 * reliably detected without suitable external bias / level translation. */
#define DOUT_PULL GPIO_NOPULL
/* Reserve PA2/PA3 (USART2), PA4 (SCK), PA5 (LED), PA13/PA14 (SWD),
 * PB3 (SWO), PC13 (button). NULL entries are disabled, NOT readings.
 * Assign only physically wired, verified GPIOs. Index 0 = hardware CH1. */
typedef struct { GPIO_TypeDef *port; uint16_t pin; } ChannelPin;
static const ChannelPin pins[CHANNELS] = {
    {GPIOB, GPIO_PIN_0},  /* CH1 - V2S3 - A3 */
    {GPIOB, GPIO_PIN_4},  /* CH2 - V4S3 - D5 */
    {GPIOA, GPIO_PIN_4},  /* CH3 - V1S3 - A2 */
    {GPIOA, GPIO_PIN_10}, /* CH4 - V3S3 - D2 */

    {GPIOA, GPIO_PIN_1},  /* CH5 - V1S2 - A1 */
    {GPIOC, GPIO_PIN_1},  /* CH6 - Horizontal - A4 */
    {GPIOB, GPIO_PIN_5},  /* CH7 - Horizontal - D4 */

    {NULL, 0},           /* CH8 */
    {NULL, 0},           /* CH9 */
    {NULL, 0},           /* CH10 */
    {NULL, 0},           /* CH11 */
    {NULL, 0},           /* CH12 */
    {NULL, 0},           /* CH13 */
    {NULL, 0}            /* CH14 */
};
static uint32_t enabled, frame, quarantined;
static int32_t baseline[CHANNELS];
static int64_t sum[CHANNELS];
static unsigned count[CHANNELS];
static void delayus(unsigned n) {
    __HAL_TIM_SET_COUNTER(&htim2,0);
    while (__HAL_TIM_GET_COUNTER(&htim2)<n) {}
}
static void send(const char *s) { HAL_UART_Transmit(&huart2,(uint8_t *)s,strlen(s),100); }
static uint32_t lowmask(void) {
    uint32_t a=GPIOA->IDR,b=GPIOB->IDR,c=GPIOC->IDR,m=0;
    for(unsigned i=0;i<CHANNELS;i++) if(enabled&(1u<<i)) {
        uint32_t bits=pins[i].port==GPIOA?a:pins[i].port==GPIOB?b:c;
        if(!(bits&pins[i].pin)) m|=1u<<i;
    }
    return m;
}
static void reset_bus(void) {
    /* Common power-down/reset; wait for the ADC filter to settle. */
    HAL_GPIO_WritePin(SCK_PORT,SCK_PIN,GPIO_PIN_SET);
    delayus(80);
    HAL_GPIO_WritePin(SCK_PORT,SCK_PIN,GPIO_PIN_RESET);
    HAL_Delay(1500);
}
void SHM_Init(void) {
    __HAL_RCC_GPIOA_CLK_ENABLE(); __HAL_RCC_GPIOB_CLK_ENABLE(); __HAL_RCC_GPIOC_CLK_ENABLE();
    GPIO_InitTypeDef g={0};
    /* Validate all assignments before touching any DOUT pin. */
    for(unsigned i=0;i<CHANNELS;i++) {
        GPIO_TypeDef *p=pins[i].port; uint16_t bit=pins[i].pin;
        if(!p && !bit) continue;
        if((p!=GPIOA && p!=GPIOB && p!=GPIOC)||!bit||(bit&(bit-1))||
           (p==SCK_PORT && (bit&SCK_PIN))||
           (p==GPIOA && (bit&(GPIO_PIN_2|GPIO_PIN_3|GPIO_PIN_5|GPIO_PIN_13|GPIO_PIN_14)))||
           (p==GPIOB && (bit&(GPIO_PIN_2|GPIO_PIN_3)))||
           (p==GPIOC && (bit&(GPIO_PIN_13|GPIO_PIN_14|GPIO_PIN_15)))) {
            send("# Invalid or reserved pin assignment\r\n");
            Error_Handler();
            return;
        }
        for(unsigned j=0;j<i;j++) if(pins[j].port==p&&pins[j].pin==bit) {
            send("# Duplicate DOUT assignment\r\n"); Error_Handler(); return;
        }
        enabled|=1u<<i;
    }
    /* Override legacy CubeMX pull-ups immediately. Also change PA0/PA1 to
     * No pull in MX_GPIO_Init before using unverified 5 V DOUT. */
    g.Mode=GPIO_MODE_INPUT; g.Pull=DOUT_PULL;
    for(unsigned i=0;i<CHANNELS;i++) if(enabled&(1u<<i)) {
        g.Pin=pins[i].pin; HAL_GPIO_Init(pins[i].port,&g);
    }
    HAL_TIM_Base_Start(&htim2);
    HAL_GPIO_WritePin(SCK_PORT,SCK_PIN,GPIO_PIN_RESET);
    g.Pin=SCK_PIN; g.Mode=GPIO_MODE_OUTPUT_PP; g.Pull=GPIO_NOPULL; g.Speed=GPIO_SPEED_FREQ_LOW;
    HAL_GPIO_Init(SCK_PORT,&g);
    reset_bus(); send("# BOOT remove load for automatic tare\r\n");
}
void SHM_Step(void) {
    uint32_t start=HAL_GetTick(), ready;
    uint32_t active=enabled & ~quarantined;
    do { ready=lowmask() & active; if(ready==active) break; } while(HAL_GetTick()-start<WAIT_MS);
    uint32_t t=HAL_GetTick(); uint32_t data[CHANNELS]={0}, good=0;
    if(ready) {
        /* Best effort: clock all physical modules, accept only ready ones.
         * An unready powered ADC is outside guaranteed datasheet timing. */
        uint32_t irq=__get_PRIMASK(); __disable_irq(); delayus(2);
        ready &= lowmask();
        for(unsigned b=0;b<25;b++) {
            HAL_GPIO_WritePin(SCK_PORT,SCK_PIN,GPIO_PIN_SET); delayus(2);
            uint32_t m=lowmask();
            /* Keep SCK high for only a few microseconds; no UART here. */
            HAL_GPIO_WritePin(SCK_PORT,SCK_PIN,GPIO_PIN_RESET);
            if(b<24) for(unsigned i=0;i<CHANNELS;i++) if(ready&(1u<<i))
                data[i]=(data[i]<<1)|((m&(1u<<i))==0);
            delayus(2);
        }
        uint32_t postLow = lowmask();

        good = ready & ~postLow;

        uint32_t newlyFailed = active & ~good;

        quarantined |= newlyFailed;

        __set_PRIMASK(irq);

        if(newlyFailed) {
            char debug[180];

            snprintf(debug, sizeof(debug),
                     "# ACTIVE=%04lX READY=%04lX POST_LOW=%04lX GOOD=%04lX FAILED=%04lX\r\n",
                     (unsigned long)active,
                     (unsigned long)ready,
                     (unsigned long)postLow,
                     (unsigned long)good,
                     (unsigned long)newlyFailed);

            send(debug);
        }
    } else if(!active) HAL_Delay(100);
    char line[512]; size_t used=(size_t)snprintf(line,sizeof line,"F,%lu,%lu",(unsigned long)++frame,(unsigned long)t);
    for(unsigned i=0;i<CHANNELS;i++) {
        const char *status="NA"; int32_t raw=0;
        if(!(enabled&(1u<<i))) status="OFF";
        else if(quarantined&(1u<<i)) status="NA";
        else if(good&(1u<<i)) {
            raw=(data[i]&0x800000u)?(int32_t)data[i]-16777216:(int32_t)data[i];
            if(raw<=-8300000 || raw>=8300000) status="SAT";
            else if(count[i]<TARE_N) {
                sum[i]+=raw; if(++count[i]==TARE_N) baseline[i]=(int32_t)(sum[i]/TARE_N);
                status="TARE";
            } else status=NULL;
        }
        int len=status?snprintf(line+used,sizeof line-used,",%s",status):
            snprintf(line+used,sizeof line-used,",%ld:%ld",(long)raw,(long)baseline[i]);
        if(len<0||(size_t)len>=sizeof line-used-2) return;
        used+=(size_t)len;
    }
    line[used++]='\r'; line[used++]='\n'; line[used]=0; send(line);
}
