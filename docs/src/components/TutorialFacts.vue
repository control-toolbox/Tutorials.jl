<script setup lang="ts">
// The line of facts under the title of a tutorial: <TutorialFacts id="lqr" />.
// Data in tutorials.ts, shared with the cards of the home page.
import { computed } from 'vue'
import { tutorials } from './tutorials'

const props = defineProps<{ id: string }>()
const tu = computed(() => tutorials.find((t) => t.id === props.id))
</script>

<template>
  <div v-if="tu" class="tuto-facts tuto-facts--page">
    <span v-for="fact in tu.facts" :key="fact" class="tuto-fact">{{ fact }}</span>
  </div>
</template>
